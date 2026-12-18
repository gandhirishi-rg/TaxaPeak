# =============================================================================
#  TaxaPeak - family trees.
#
#  Samples (+ the type strains they matched) -> alignment -> tree -> charts.
#  This is an extra of the app; the pipeline script itself has no tree step.
#
#  Alignment:  DECIPHER::AlignSeqs
#  Distances:  ape::dist.dna (each pair is compared over the bases it shares)
#  Trees:      neighbor-joining (ape), UPGMA and maximum likelihood (phangorn)
#  Plain functions, no Shiny inside, so tests/test_app.R can check them.
# =============================================================================

tp_tree_packages <- function() c("ape", "phangorn", "DECIPHER")
tp_tree_missing <- function() {
  p <- tp_tree_packages()
  p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
}

TP_TREE_METHODS <- c("Neighbor-joining (NJ) - fast, the usual first tree" = "nj",
                     "UPGMA - simple clustering, assumes a steady clock" = "upgma",
                     "Maximum likelihood (ML) - slower, uses a model of DNA change" = "ml")
TP_TREE_MODELS <- c("Kimura 2-parameter (K80)" = "K80", "Jukes-Cantor (JC69)" = "JC69",
                    "Tamura-Nei (TN93)" = "TN93", "Plain share of differences (p-distance)" = "raw")
TP_TREE_VIEWS <- c("Phylogram (branch length = change)" = "phylogram",
                   "Cladogram (branching order only)" = "cladogram",
                   "Circular" = "fan", "Unrooted" = "unrooted")
TP_TREE_MAX <- 300          # more sequences than this are refused (alignment gets slow)
TP_TREE_MAX_ML <- 300       # 300 sequences took about 1.5 minutes here (2 cores)
TP_GROUP_COLORS <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#B8860B", "#56B4E9", "#7F3C8D", "#11A579")
TP_REF_COLOR <- "#555B6E"

# ---- which sequences? -------------------------------------------------------------
# Samples that passed the quality check, optionally only some groups / genera
tp_tree_samples <- function(res, groups = NULL, genera = NULL) {
  p <- res$pairs[res$pairs$Pass & nzchar(res$pairs$Sequence), , drop = FALSE]
  id <- res$identification
  name <- genus <- rep(NA_character_, nrow(p))
  if (!is.null(id) && nrow(id)) {
    m <- match(p$Sample_Key, id$Sample_Key)
    name <- id$Assigned_Name[m]
    genus <- id$Genus[m]
  }
  genus[is.na(genus)] <- "(no genus)"
  keep <- rep(TRUE, nrow(p))
  if (length(groups)) keep <- keep & p$Group %in% groups
  if (length(genera)) keep <- keep & genus %in% genera
  p <- p[keep, , drop = FALSE]
  sid <- as.character(p$Name %||% p$Sample_ID)     # the sample's own name, with its folder where two are the same
  label <- paste0(p$Sample_Key, " | ", sid, ifelse(is.na(name[keep]), "", paste0(" | ", name[keep])))
  data.frame(Key = p$Sample_Key, Label = make.unique(label, sep = " #"), Kind = rep("sample", nrow(p)),
             Group = p$Group, Genus = genus[keep], ID = sid, Name = ifelse(is.na(name[keep]), "", name[keep]),
             Sequence = p$Sequence, stringsAsFactors = FALSE)
}

# The best BLAST hits of those samples: accession + name, most often hit first
tp_tree_ref_accessions <- function(res, keys, n_per_sample = 1) {
  h <- res$hits
  if (is.null(h) || !nrow(h) || n_per_sample < 1) return(NULL)
  h <- h[h$Sample_Key %in% keys & !is.na(h$Accession), , drop = FALSE]
  if (!nrow(h)) return(NULL)
  rk <- if ("Hit_Rank" %in% names(h)) h$Hit_Rank else stats::ave(seq_len(nrow(h)), h$Sample_Key, FUN = seq_along)
  h <- h[rk <= n_per_sample, , drop = FALSE]
  nm <- if ("Scientific_Name" %in% names(h)) ifelse(is.na(h$Scientific_Name), h$Description, h$Scientific_Name) else h$Description
  named <- !grepl("uncultured|unidentified|environmental sample|metagenome", paste(nm, h$Description), ignore.case = TRUE)
  h <- h[named, , drop = FALSE]; nm <- nm[named]         # a nameless sequence cannot be a yardstick
  if (!nrow(h)) return(NULL)
  out <- data.frame(Accession = h$Accession, Name = nm, stringsAsFactors = FALSE)
  out$Times <- stats::ave(seq_len(nrow(out)), out$Accession, FUN = length)
  out <- out[!duplicated(out$Accession), , drop = FALSE]
  out[order(-out$Times, out$Name), , drop = FALSE]
}

# "NR_1.1, NR_2.1  NR_3" -> c("NR_1.1", "NR_2.1", "NR_3")
tp_parse_accessions <- function(text) {
  a <- unlist(strsplit(text %||% "", "[,;[:space:]]+"))
  a <- unique(a[nzchar(a)])
  a[grepl("^[A-Za-z0-9_.]+$", a)]
}

# ---- getting reference sequences from NCBI (kept in the results folder) -----------
tp_parse_fasta <- function(txt) {
  lines <- unlist(strsplit(txt, "\r?\n"))
  lines <- lines[nzchar(trimws(lines))]
  h <- grep("^>", lines)
  if (!length(h)) return(data.frame(Header = character(0), Sequence = character(0), stringsAsFactors = FALSE))
  ends <- c(h[-1] - 1, length(lines))
  sq <- mapply(function(a, b) if (b > a) paste(lines[(a + 1):b], collapse = "") else "", h, ends)
  sq <- toupper(gsub("[^A-Za-z]", "", sq))
  sq <- gsub("U", "T", sq)
  sq <- gsub("[^ACGTRYSWKMBDHVN]", "N", sq)
  data.frame(Header = sub("^>\\s*", "", lines[h]), Sequence = unname(sq), stringsAsFactors = FALSE)
}

# "NR_115714.1 Bacillus cereus strain ATCC 14579 16S ribosomal RNA, complete sequence" -> "Bacillus cereus ATCC 14579"
tp_ref_name <- function(header) {
  x <- sub("^\\S+\\s*", "", header)
  x <- sub(",?\\s*(partial|complete) (sequence|cds|genome).*$", "", x, ignore.case = TRUE)
  x <- sub("\\s*(16S|18S|23S|small subunit|large subunit) (ribosomal RNA|rRNA).*$", "", x, ignore.case = TRUE)
  x <- gsub("\\s+strain\\s+", " ", x)
  x <- trimws(gsub("\\s+", " ", x))
  ifelse(nzchar(x), x, "reference")
}

tp_fetch_fasta <- function(E, accessions, S, cache_dir, fetch = NULL, on_progress = function(i, n) NULL) {
  accessions <- unique(trimws(accessions))
  accessions <- accessions[nzchar(accessions)]
  if (!length(accessions)) return(data.frame(Accession = character(0), Header = character(0), Sequence = character(0), stringsAsFactors = FALSE))
  dir <- file.path(cache_dir, "refseq")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  cache_file <- function(a) file.path(dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", a), ".fasta"))
  todo <- accessions[!file.exists(cache_file(accessions))]
  if (length(todo)) {
    if (is.null(fetch)) fetch <- function(batch)
      E$eutils_call("efetch.fcgi", list(db = "nuccore", id = paste(batch, collapse = ","), rettype = "fasta", retmode = "text"), S)
    batches <- split(todo, ceiling(seq_along(todo) / 40))
    bare <- function(a) sub("\\.\\d+$", "", a)
    for (b in seq_along(batches)) {
      on_progress(b, length(batches))
      txt <- tryCatch(fetch(batches[[b]]), error = function(e) NULL)
      if (is.null(txt) || !nzchar(txt)) next
      rec <- tp_parse_fasta(txt)
      got <- sub("\\s.*$", "", rec$Header)
      for (a in batches[[b]]) {
        i <- which(got == a | bare(got) == bare(a))[1]
        if (is.na(i) || nchar(rec$Sequence[i]) < 50) next
        writeLines(c(paste0(">", rec$Header[i]), rec$Sequence[i]), cache_file(a))
      }
    }
  }
  have <- accessions[file.exists(cache_file(accessions))]
  rec <- lapply(have, function(a) tp_parse_fasta(paste(readLines(cache_file(a), warn = FALSE), collapse = "\n"))[1, ])
  out <- if (length(rec)) do.call(rbind, rec) else data.frame(Header = character(0), Sequence = character(0), stringsAsFactors = FALSE)
  out <- cbind(Accession = have, out, stringsAsFactors = FALSE)
  attr(out, "missing") <- setdiff(accessions, have)
  out
}

# References as rows that fit under the samples
tp_tree_refs <- function(fetched) {
  if (is.null(fetched) || !nrow(fetched)) return(NULL)
  label <- paste0(tp_ref_name(fetched$Header), " | ", fetched$Accession)
  data.frame(Key = fetched$Accession, Label = make.unique(label, sep = " #"), Kind = rep("ref", nrow(fetched)),
             Group = rep("Type strain / reference", nrow(fetched)), Genus = sub("\\s.*$", "", tp_ref_name(fetched$Header)),
             ID = fetched$Accession, Name = tp_ref_name(fetched$Header),
             Sequence = fetched$Sequence, stringsAsFactors = FALSE)
}

# ---- same direction for everybody ---------------------------------------------------
tp_kmers <- function(s, k = 8) {
  n <- nchar(s)
  if (n < k) character(0) else unique(substring(s, 1:(n - k + 1), k:n))
}
# Turn a sequence round if it reads the other way than `guide` (a sample; samples read forward)
tp_orient <- function(seqs, guide, revcomp) {
  kg <- tp_kmers(guide)
  for (i in seq_along(seqs)) {
    f <- sum(tp_kmers(seqs[i]) %in% kg)
    rc <- revcomp(seqs[i])
    r <- sum(tp_kmers(rc) %in% kg)
    if (r > 20 && r > 1.5 * f) seqs[i] <- rc
  }
  seqs
}

# ---- alignment ------------------------------------------------------------------------
# Named character vector -> character matrix (one row per sequence, one column per position)
tp_align <- function(seqs) {
  x <- Biostrings::DNAStringSet(seqs)
  a <- suppressWarnings(DECIPHER::AlignSeqs(x, verbose = FALSE, processors = 1))
  m <- do.call(rbind, strsplit(as.character(a), "", fixed = TRUE))
  rownames(m) <- names(seqs)
  m[, colSums(m != "-") > 0, drop = FALSE]
}

# How many positions do two sequences both cover?
tp_shared <- function(aln) {
  m <- tcrossprod((aln != "-") * 1)
  dimnames(m) <- list(rownames(aln), rownames(aln))
  m
}

# Leave out sequences that share too little with others (they cover another part of the gene)
tp_drop_low_overlap <- function(aln, min_shared) {
  dropped <- character(0)
  repeat {
    sh <- tp_shared(aln)
    diag(sh) <- Inf
    bad <- sh < min_shared
    if (!any(bad) || nrow(aln) <= 3) break
    nb <- rowSums(bad)
    cand <- names(nb)[nb == max(nb)]
    len <- rowSums(aln[cand, , drop = FALSE] != "-")
    worst <- cand[which.min(len)]
    dropped <- c(dropped, worst)
    aln <- aln[rownames(aln) != worst, , drop = FALSE]
  }
  list(aln = aln[, colSums(aln != "-") > 0, drop = FALSE], dropped = dropped)
}

# Percent identity of every pair, over the clear bases both have
tp_identity <- function(aln) {
  bases <- c("A", "C", "G", "T")
  same <- Reduce(`+`, lapply(bases, function(b) tcrossprod((aln == b) * 1)))
  both <- tcrossprod(matrix(aln %in% bases, nrow(aln)) * 1)
  id <- 100 * same / both
  id[both == 0] <- NA
  dimnames(id) <- list(rownames(aln), rownames(aln))
  id
}

tp_dnabin <- function(aln) ape::as.DNAbin(tolower(aln))

# ---- the tree --------------------------------------------------------------------------
tp_build_tree <- function(aln, method = "nj", model = "K80", boot = 0, seed = 2026) {
  if (nrow(aln) < 3) stop("A tree needs at least 3 sequences.", call. = FALSE)
  set.seed(seed)
  info <- list()
  if (method == "ml") {
    if (nrow(aln) < 4) stop("A maximum-likelihood tree needs at least 4 sequences.", call. = FALSE)
    pd <- phangorn::phyDat(tolower(aln), type = "DNA")
    dm <- phangorn::dist.ml(pd, model = "JC69")
    if (any(!is.finite(dm))) dm <- phangorn::dist.hamming(pd)
    fit <- phangorn::pml(phangorn::NJ(dm), data = pd, k = 4)
    fit <- phangorn::optim.pml(fit, model = "GTR", optGamma = TRUE, rearrangement = "NNI",
                               control = phangorn::pml.control(trace = 0))
    tree <- fit$tree
    info$logLik <- as.numeric(stats::logLik(fit))
  } else {
    dna <- tp_dnabin(aln)
    d <- ape::dist.dna(dna, model = model, pairwise.deletion = TRUE)
    if (any(!is.finite(d))) {
      dm <- as.matrix(d)
      bad <- which(!is.finite(dm) & upper.tri(dm), arr.ind = TRUE)[1, ]
      stop(sprintf("The distance between '%s' and '%s' cannot be calculated: they are too different or share no bases. Leave one of them out, or use the plain share of differences.",
                   rownames(dm)[bad[1]], colnames(dm)[bad[2]]), call. = FALSE)
    }
    build <- function(dd) if (method == "upgma") phangorn::upgma(dd) else ape::nj(dd)
    tree <- build(d)
    if (boot > 0) {
      fun <- function(x) {
        dd <- ape::dist.dna(x, model = model, pairwise.deletion = TRUE)
        if (any(!is.finite(dd))) dd[!is.finite(dd)] <- 2 * max(dd[is.finite(dd)], 0.5)
        build(dd)
      }
      bs <- ape::boot.phylo(tree, dna, fun, B = boot, quiet = TRUE)
      lab <- as.character(round(100 * bs / boot))
      lab[is.na(bs)] <- ""
      tree$node.label <- lab
    }
  }
  tree$edge.length[tree$edge.length < 0] <- 0        # NJ can give tiny negative lengths
  list(tree = tree, method = method, model = if (method == "ml") "GTR+G" else model, boot = if (method == "ml") 0 else boot,
       seed = seed, info = info)
}

# Root at the middle of the longest path, on one sequence (an outgroup), or not at all
tp_root_tree <- function(tree, how = "midpoint") {
  if (identical(how, "none")) return(tree)
  t <- if (identical(how, "midpoint")) {
    tryCatch(phangorn::midpoint(tree, node.labels = "support"), error = function(e) phangorn::midpoint(tree))
  } else {
    if (!how %in% tree$tip.label) return(tree)
    ape::root(tree, outgroup = how, resolve.root = TRUE, edgelabel = TRUE)
  }
  ape::ladderize(t, right = FALSE)
}

tp_tip_colors <- function(tips) {
  groups <- unique(tips$Group[tips$Kind == "sample"])
  pal <- stats::setNames(rep(TP_GROUP_COLORS, length.out = length(groups)), groups)
  ifelse(tips$Kind == "ref", TP_REF_COLOR, pal[tips$Group])
}

# ---- your names, groups and colours ----------------------------------------------------------
# For every sequence of a tree (by the label it was built with): the name shown and its group;
# for every group: its name and colour; and how colour is used. Kept in the results folder
# (TaxaPeak_tree_style.json), so the next tree of the same results keeps them.
TP_STYLE_FILE <- "TaxaPeak_tree_style.json"
TP_STYLE_MAX_GROUPS <- 30
TP_STYLE_NAME_MAX <- 80
TP_INK <- "#2B2D42"
TP_STYLE_OPTS <- c(colour_names = TRUE, colour_branches = FALSE, dots = FALSE, legend = TRUE, italic_refs = TRUE)
# How the tree is drawn (Tree page, "Drawing"): kept with the names and colours
TP_DRAW <- list(arms = "tips", slant = FALSE, stretch = 1, line = 1.5, space = 1, align = FALSE, order = "built",
                boot_min = 50, scale_bar = TRUE)
TP_DRAW_ARMS <- c("By the number of sequences below a branch (the usual cladogram)" = "tips",
                  "All levels the same length (even steps)" = "even")
TP_DRAW_ORDER <- c("As built" = "built", "Smaller groups on top" = "small", "Larger groups on top" = "large")
TP_DRAW_BOOT <- c("From 50 %" = "50", "From 70 %" = "70", "From 90 %" = "90", "All" = "0")
# Checked values only: from the page or from a file. A value that does not fit keeps the one in `base`.
tp_draw_fit <- function(d, base = TP_DRAW) {
  out <- if (!is.list(base) || identical(base, TP_DRAW)) TP_DRAW else tp_draw_fit(base)   # the base is checked too
  if (!is.list(d)) return(out)
  one <- function(v) if (length(v) == 1) v else NA
  lg <- function(v, def) { v <- suppressWarnings(as.logical(one(v))); if (is.na(v)) def else v }
  nm <- function(v, lo, hi, def) { v <- suppressWarnings(as.numeric(one(v))); if (!is.finite(v)) def else min(hi, max(lo, v)) }
  ch <- function(v, ok, def) { v <- suppressWarnings(as.character(one(v))); if (!is.na(v) && v %in% ok) v else def }
  out$arms <- ch(d$arms, unname(TP_DRAW_ARMS), out$arms)
  out$slant <- lg(d$slant, out$slant)
  out$stretch <- round(nm(d$stretch, 0.3, 1, out$stretch), 2)
  out$line <- round(nm(d$line, 0.5, 4, out$line), 2)
  out$space <- round(nm(d$space, 0.6, 2, out$space), 2)
  out$align <- lg(d$align, out$align)
  out$order <- ch(d$order, unname(TP_DRAW_ORDER), out$order)
  out$boot_min <- as.numeric(ch(as.character(d$boot_min), unname(TP_DRAW_BOOT), as.character(out$boot_min)))
  out$scale_bar <- lg(d$scale_bar, out$scale_bar)
  out
}
TP_STYLE_PATTERNS <- c("Sample, then its name (12 Bacillus cereus)" = "id_name",
                       "Sample only (12)" = "id",
                       "Name, then the sample (Bacillus cereus 12)" = "name_id",
                       "As the tree was built (S0001 | 12 | Bacillus cereus)" = "built")

# Text from the page or from a file: one line, no control characters, not too long
tp_style_text <- function(x, max = TP_STYLE_NAME_MAX) {
  x <- suppressWarnings(as.character(x))
  if (!length(x) || is.na(x[1])) return("")
  x <- gsub("[[:cntrl:]]+", " ", x[1])
  x <- trimws(gsub("\\s+", " ", x))
  if (nchar(x) > max) x <- substr(x, 1, max)
  x
}
tp_style_colour <- function(x, default = TP_INK) {
  x <- suppressWarnings(as.character(x))
  if (length(x) && !is.na(x[1]) && grepl("^#[0-9A-Fa-f]{6}$", x[1])) toupper(x[1]) else default
}

# The names a pattern gives every sequence
tp_style_pattern_names <- function(tips, pattern) {
  id <- if ("ID" %in% names(tips)) as.character(tips$ID) else tips$Key
  nm <- if ("Name" %in% names(tips)) as.character(tips$Name) else rep("", nrow(tips))
  id[is.na(id)] <- ""; nm[is.na(nm)] <- ""
  ref <- tips$Kind == "ref"
  out <- switch(pattern,
                id_name = ifelse(ref, paste0(nm, " (", id, ")"), trimws(paste(id, nm))),
                id      = ifelse(ref, nm, id),
                name_id = ifelse(ref, paste0(nm, " (", id, ")"), trimws(paste(nm, id))),
                tips$Label)
  out[!nzchar(out) | out == " ()"] <- tips$Label[!nzchar(out) | out == " ()"]
  vapply(out, tp_style_text, "", USE.NAMES = FALSE)
}

# The start: one group per folder of samples, the type strains in grey, names as built
tp_tree_style_default <- function(tips, ref_word = "type strains") {
  sg <- unique(tips$Group[tips$Kind == "sample"])
  has_ref <- any(tips$Kind == "ref")
  groups <- data.frame(Key = c(paste0("g", seq_along(sg)), if (has_ref) "ref", "none"),
                       Name = c(ifelse(sg %in% c("All", "(top folder)"), "Your samples", sg),
                                if (has_ref) paste0(toupper(substr(ref_word, 1, 1)), substring(ref_word, 2)), "No group"),
                       Colour = c(rep(TP_GROUP_COLORS, length.out = length(sg)), if (has_ref) TP_REF_COLOR, TP_INK),
                       stringsAsFactors = FALSE)
  groups$Name <- vapply(groups$Name, tp_style_text, "", max = 40, USE.NAMES = FALSE)
  key <- ifelse(tips$Kind == "ref", "ref", paste0("g", match(tips$Group, sg)))
  list(groups = groups, group = stats::setNames(key, tips$Label), name = stats::setNames(tips$Label, tips$Label),
       opts = as.list(TP_STYLE_OPTS), draw = TP_DRAW)
}

# A style that fits these sequences: whatever is known and valid is kept, the rest is the
# default. Used for a style read from disk and after every change from the page.
tp_tree_style_fit <- function(style, tips, ref_word = "type strains") {
  d <- tp_tree_style_default(tips, ref_word)
  if (!is.list(style)) return(d)
  g <- style$groups
  if (is.list(g) && !is.data.frame(g)) g <- tryCatch(as.data.frame(do.call(rbind, lapply(g, unlist)), stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.data.frame(g) && all(c("Key", "Name", "Colour") %in% names(g)) && nrow(g) >= 1) {
    g <- data.frame(Key = as.character(g$Key), Name = as.character(g$Name), Colour = as.character(g$Colour), stringsAsFactors = FALSE)
    g <- g[!is.na(g$Key) & grepl("^[a-z0-9]{1,12}$", g$Key) & !duplicated(g$Key), , drop = FALSE]
    g$Name <- vapply(g$Name, tp_style_text, "", max = 40, USE.NAMES = FALSE)
    g$Name[!nzchar(g$Name)] <- "Group"
    g$Colour <- vapply(g$Colour, tp_style_colour, "", USE.NAMES = FALSE)
    own <- g[!g$Key %in% d$groups$Key, , drop = FALSE]
    keep <- g[g$Key %in% d$groups$Key, , drop = FALSE]
    # the groups of these sequences (from the defaults, with your names and colours) and your own groups
    base <- d$groups
    i <- match(keep$Key, base$Key)
    base$Name[i] <- keep$Name; base$Colour[i] <- keep$Colour
    g <- rbind(base[base$Key != "none", , drop = FALSE], utils::head(own, TP_STYLE_MAX_GROUPS), base[base$Key == "none", , drop = FALSE])
  } else g <- d$groups
  pick <- function(v, default, ok) {
    v <- unlist(v)
    out <- default
    if (length(v) && !is.null(names(v))) {
      k <- intersect(names(out), names(v))
      val <- stats::setNames(as.character(v[k]), k)
      good <- !is.na(val) & ok(val)
      out[k[good]] <- val[good]
    }
    out
  }
  grp <- pick(style$group, d$group, function(v) v %in% g$Key)
  nm <- pick(style$name, d$name, function(v) nzchar(vapply(v, tp_style_text, "")))
  nm <- stats::setNames(vapply(nm, tp_style_text, "", USE.NAMES = FALSE), names(nm))
  o <- as.list(TP_STYLE_OPTS)
  if (is.list(style$opts)) for (k in names(o)) {
    v <- suppressWarnings(as.logical(style$opts[[k]]))
    if (length(v) == 1 && !is.na(v)) o[[k]] <- v
  }
  list(groups = g, group = grp, name = nm, opts = o, draw = tp_draw_fit(style$draw))
}

# Kept in the results folder. Names of sequences that are not in this tree are kept too.
tp_tree_style_write <- function(style, dir) {
  if (is.null(style) || is.null(dir) || !nzchar(dir) || !dir.exists(dir)) return(FALSE)
  tips <- data.frame(Label = names(style$name), Name = unname(style$name), Group = unname(style$group[names(style$name)]), stringsAsFactors = FALSE)
  old <- tp_tree_style_read(dir)
  if (!is.null(old)) {
    more <- setdiff(names(old$name), tips$Label)
    more <- utils::head(more, 2000)
    if (length(more)) tips <- rbind(tips, data.frame(Label = more, Name = unname(old$name[more]), Group = unname(old$group[more]), stringsAsFactors = FALSE))
  }
  x <- list(made_by = "TaxaPeak", version = 2L, groups = style$groups, tips = tips, opts = style$opts, draw = tp_draw_fit(style$draw))
  tryCatch({ jsonlite::write_json(x, file.path(dir, TP_STYLE_FILE), auto_unbox = TRUE, pretty = TRUE); TRUE }, error = function(e) FALSE)
}
tp_tree_style_read <- function(dir) {
  f <- file.path(dir %||% "", TP_STYLE_FILE)
  if (!nzchar(dir %||% "") || !file.exists(f) || isTRUE(file.size(f) > 2e6)) return(NULL)
  x <- tryCatch(jsonlite::read_json(f, simplifyVector = TRUE), error = function(e) NULL)
  if (!is.list(x) || !is.data.frame(x$tips) || !all(c("Label", "Name", "Group") %in% names(x$tips))) return(NULL)
  t <- x$tips
  list(groups = x$groups, group = stats::setNames(as.character(t$Group), as.character(t$Label)),
       name = stats::setNames(as.character(t$Name), as.character(t$Label)), opts = x$opts, draw = x$draw)
}

# Name, group and colour of each of these labels
tp_tree_style_for <- function(style, labels) {
  key <- unname(style$group[labels]); key[is.na(key)] <- "none"
  col <- style$groups$Colour[match(key, style$groups$Key)]; col[is.na(col)] <- TP_INK
  nm <- unname(style$name[labels]); nm[is.na(nm) | !nzchar(nm)] <- labels[is.na(nm) | !nzchar(nm)]
  list(key = key, colour = col, name = nm)
}

# Branches whose tips all belong to one group take its colour
tp_edge_colours <- function(tree, key, colour_of, default = "#3B3D52") {
  n <- length(tree$tip.label)
  sets <- vector("list", n + tree$Nnode)
  for (i in seq_len(n)) sets[[i]] <- key[i]
  po <- ape::reorder.phylo(tree, "postorder")
  for (e in seq_len(nrow(po$edge))) {
    p <- po$edge[e, 1]; ch <- po$edge[e, 2]
    sets[[p]] <- union(sets[[p]], sets[[ch]])
  }
  vapply(tree$edge[, 2], function(ch) {
    s <- sets[[ch]]
    if (length(s) == 1 && !identical(s, "none") && !is.na(colour_of[s])) unname(colour_of[s]) else default
  }, "")
}

# The groups shown in the legend: those in use, in your order
tp_style_legend <- function(style, keys) {
  if (is.null(style)) return(NULL)
  o <- style$opts
  if (!isTRUE(o$legend) || !(isTRUE(o$colour_names) || isTRUE(o$colour_branches) || isTRUE(o$dots))) return(NULL)
  used <- style$groups[style$groups$Key %in% keys & style$groups$Key != "none", , drop = FALSE]
  if (nrow(used)) used else NULL
}

tp_tree_height <- function(n_tips, view = "phylogram", n_legend = 0, space = 1) {
  extra <- if (n_legend > 0) 26 * ceiling(n_legend / 4) + 24 else 0
  if (view %in% c("fan", "unrooted")) return(as.integer(max(820, min(1500, 14 * n_tips + 700)) + extra))
  as.integer(max(380, 21 * space * n_tips + 120) + extra)
}

tp_plot_tree <- function(tree, tips, view = "phylogram", show_boot = TRUE, cex = 0.85, title = NULL, style = NULL) {
  m <- match(tree$tip.label, tips$Label)
  o <- if (is.null(style)) as.list(TP_STYLE_OPTS) else style$opts
  if (is.null(style)) {
    col <- tp_tip_colors(tips)[m]; key <- NULL; shown <- tree$tip.label
  } else {
    st <- tp_tree_style_for(style, tree$tip.label)
    col <- st$colour; key <- st$key; shown <- st$name
  }
  label_col <- if (isTRUE(o$colour_names)) col else rep(TP_INK, length(col))
  is_ref <- tips$Kind[m] == "ref"
  font <- ifelse(is_ref, if (isTRUE(o$italic_refs)) 3 else 1, 2)
  edge_col <- "#3B3D52"
  if (!is.null(style) && isTRUE(o$colour_branches)) edge_col <- tp_edge_colours(tree, key, stats::setNames(style$groups$Colour, style$groups$Key))
  dots <- !is.null(style) && isTRUE(o$dots)
  leg <- tp_style_legend(style, key)
  dr <- tp_draw_fit(style$draw)
  if (dr$order != "built" && view %in% c("phylogram", "cladogram")) {
    # order of the branches; colours and names follow their tips
    lt <- ape::ladderize(tree, right = dr$order == "small")
    o2 <- match(lt$tip.label, tree$tip.label)
    tree <- lt; label_col <- label_col[o2]; font <- font[o2]; col <- col[o2]; shown <- shown[o2]
    if (!is.null(key)) key <- key[o2]
    if (!is.null(style) && isTRUE(o$colour_branches)) edge_col <- tp_edge_colours(tree, key, stats::setNames(style$groups$Colour, style$groups$Key))
  }
  tree$tip.label <- shown
  use_len <- view != "cladogram"
  type <- if (view == "cladogram") (if (isTRUE(dr$slant)) "cladogram" else "phylogram") else view
  if (!is.null(leg)) {                         # the legend gets a band of its own under the tree
    ncol <- min(nrow(leg), if (type %in% c("fan", "unrooted")) 3 else 4)
    rows <- ceiling(nrow(leg) / ncol)
    h_in <- (rows * 1.45 + 0.9) * graphics::par("csi") * max(cex, 0.6)
    graphics::layout(matrix(1:2, ncol = 1), heights = c(1, graphics::lcm(h_in * 2.54)))
    on.exit(graphics::layout(1), add = TRUE)
  }
  op <- graphics::par(mar = c(if (view == "phylogram") 2.2 else 0.6, 0.6, if (is.null(title)) 0.6 else 2.4, 0.6), xpd = NA)
  on.exit(graphics::par(op), add = TRUE)
  depth <- if (use_len) max(ape::node.depth.edgelength(tree)) else 1
  lim <- list(NULL, NULL)
  if (type %in% c("fan", "unrooted")) {
    # Make room for the labels around the tree. Lay the tree out once on a throw-away device to learn
    # its size, then give the longest label the space it needs on the real device.
    cex <- cex * 0.9
    cur <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    pp <- tryCatch({
      ape::plot.phylo(tree, type = type, cex = cex, lab4ut = "axial", plot = FALSE)
      get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
    }, error = function(e) NULL)
    grDevices::dev.off()
    if (cur > 1) grDevices::dev.set(cur)
    if (!is.null(pp)) {
      half_in <- min(graphics::par("pin")) / 2
      label_in <- max(graphics::strwidth(tree$tip.label, units = "inches", cex = cex, font = 2)) + 0.15 + if (dots) 0.12 else 0
      share <- max(0.18, 1 - label_in / half_in)            # share of the radius left for the tree itself
      xr <- range(pp$xx); yr <- range(pp$yy)
      hs <- max(diff(xr), diff(yr)) / 2 / share
      lim <- list(mean(xr) + c(-1, 1) * hs, mean(yr) + c(-1, 1) * hs)
    }
  }
  rightwards <- type %in% c("phylogram", "cladogram")
  if (!use_len) depth <- if (dr$arms == "even") max(ape::node.depth(tree, method = 2)) else max(ape::node.depth(tree, method = 1))
  off <- if (rightwards) (if (use_len) 0.012 * depth else 0.004 * depth + 0.1) else 0
  if (dots) off <- off + if (rightwards) (if (use_len) 0.02 * depth else 0.008 * depth + 0.1) else 0.025 * depth
  if (rightwards && dr$stretch < 1) {
    # shorter arms: the branches take this share of the width the names leave free
    label_in <- max(graphics::strwidth(tree$tip.label, units = "inches", cex = cex, font = 2)) + 0.2
    free <- max(0.15, 1 - label_in / graphics::par("pin")[1])
    lim[[1]] <- c(0, depth / (free * dr$stretch))
  }
  ape::plot.phylo(tree, type = type, use.edge.length = use_len, node.depth = if (dr$arms == "even") 2 else 1,
                  tip.color = label_col, font = font, cex = cex,
                  label.offset = off, x.lim = lim[[1]], y.lim = lim[[2]], align.tip.label = isTRUE(dr$align) && use_len && rightwards,
                  edge.width = dr$line, edge.color = edge_col, lab4ut = "axial", underscore = TRUE)
  if (dots) ape::tiplabels(pch = 19, col = col, cex = cex * 0.95)
  lab <- tree$node.label
  if (show_boot && !is.null(lab) && rightwards && dr$boot_min < 101) {
    num <- suppressWarnings(as.numeric(lab))
    lab[is.na(num) | num < dr$boot_min] <- ""
    ape::nodelabels(lab, frame = "none", adj = c(1.15, -0.4), cex = cex * 0.82, col = "#C42A37", font = 2)
  }
  if (view == "phylogram" && isTRUE(dr$scale_bar)) ape::add.scale.bar(x = 0, y = 0.35, cex = cex * 0.85, lwd = max(1, dr$line))   # below the lowest tip
  if (!is.null(title)) graphics::title(main = title, cex.main = 1.05, adj = 0, line = 1)
  if (!is.null(leg)) {
    graphics::par(mar = c(0, 0.6, 0, 0.6))
    graphics::plot.new()
    graphics::legend("topleft", legend = leg$Name, col = leg$Colour, pch = 15, pt.cex = 1.7, text.col = TP_INK,
                     bty = "n", ncol = ncol, cex = cex, x.intersp = 0.9, y.intersp = 1.25)
  }
  invisible()
}

# ---- charts -----------------------------------------------------------------------------
tp_short <- function(x, n = 34) ifelse(nchar(x) > n, paste0(substr(x, 1, n - 2), ".."), x)

tp_plot_identity <- function(idm, order = rownames(idm)) {
  idm <- idm[order, order, drop = FALSE]
  n <- nrow(idm)
  df <- data.frame(A = rep(rownames(idm), times = n), B = rep(colnames(idm), each = n), Identity = as.vector(idm), stringsAsFactors = FALSE)
  df$A <- factor(df$A, levels = rev(order))
  df$B <- factor(df$B, levels = order)
  lo <- floor(min(df$Identity, na.rm = TRUE))
  g <- ggplot(df, aes(x = B, y = A, fill = Identity)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_gradientn(colours = c("#2F6FE0", "#DCE8FB", "#FFF3E2", "#F4A261", "#C42A37"), limits = c(min(lo, 90), 100),
                         na.value = "grey90", name = "% identity") +
    scale_x_discrete(labels = function(l) tp_short(l, 26), position = "top") +
    scale_y_discrete(labels = function(l) tp_short(l, 44)) +
    labs(x = NULL, y = NULL,
         caption = "Each pair is compared over the bases both sequences have.\nFor naming, 99 % is the species threshold and 97 % the genus threshold.") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 55, hjust = 0, vjust = 0), panel.grid = element_blank(),
          plot.caption = element_text(colour = "grey35", hjust = 0), legend.position = "right")
  if (n <= 24) g <- g + geom_text(aes(label = ifelse(is.na(Identity), "", sprintf("%.1f", Identity))), size = if (n <= 12) 3.2 else 2.4, colour = "#2B2D42")
  if (n > 60) g <- g + theme(axis.text.x = element_blank(), axis.text.y = element_text(size = max(4, 11 * 60 / n)))   # too many to read every name
  g
}
# Heights on the page of the charts of a tree with n sequences (pixels)
tp_identity_height <- function(n) if (n <= 40) max(420, 150 + 27 * n) else min(1500, 300 + 8 * n)
tp_alignment_height <- function(n) if (n <= 100) max(300, 150 + 17 * n) else 150 + 9 * n

# The alignment as a picture: grey = same as most sequences, colour = a different base
tp_alignment_classes <- function(aln) {
  bases <- c("A", "C", "G", "T")
  is_base <- matrix(aln %in% bases, nrow(aln))
  counts <- vapply(bases, function(b) colSums(aln == b), numeric(ncol(aln)))
  if (is.null(dim(counts))) counts <- matrix(counts, nrow = 1, dimnames = list(NULL, bases))
  maj <- bases[max.col(counts, ties.method = "first")]
  cls <- matrix("same", nrow(aln), ncol(aln), dimnames = dimnames(aln))
  diff <- is_base & aln != matrix(maj, nrow(aln), ncol(aln), byrow = TRUE)
  cls[diff] <- aln[diff]
  cls[aln == "-"] <- "gap"
  cls[!is_base & aln != "-"] <- "other"
  list(cls = cls, covered = colSums(is_base), agree = ifelse(colSums(is_base) > 0, apply(counts, 1, max) / pmax(colSums(is_base), 1), NA))
}

tp_plot_alignment <- function(aln, order = rownames(aln)) {
  aln <- aln[order, , drop = FALSE]
  cc <- tp_alignment_classes(aln)$cls
  df <- data.frame(Position = rep(seq_len(ncol(cc)), each = nrow(cc)), Sequence = rep(rownames(cc), times = ncol(cc)),
                   Class = as.vector(cc), stringsAsFactors = FALSE)
  df$Sequence <- factor(df$Sequence, levels = rev(order))
  df$Class <- factor(df$Class, levels = c("A", "C", "G", "T", "same", "other", "gap"))
  ggplot(df, aes(x = Position, y = Sequence, fill = Class)) +
    geom_raster() +
    scale_fill_manual(values = c(A = "#2A9D8F", C = "#3A86FF", G = "#2B2D42", T = "#E63946", same = "#E6E0D4", other = "#B07AA1", gap = "#FFFFFF"),
                      breaks = c("A", "C", "G", "T", "same", "other"),
                      labels = c("A", "C", "G", "T", "same as most sequences", "N or two bases"), drop = FALSE, name = NULL) +
    scale_y_discrete(labels = function(l) tp_short(l, 44)) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = "Position in the alignment", y = NULL,
         caption = "Grey = the base most sequences have. A coloured mark = this sequence has another base there.\nWhite = no data (a gap, or the read is shorter).") +
    guides(fill = guide_legend(nrow = 1)) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "top", plot.caption = element_text(colour = "grey35", hjust = 0),
          axis.text.y = element_text(size = if (nrow(aln) > 100) 6 else 9))
}

tp_plot_conservation <- function(aln, window = 15) {
  a <- tp_alignment_classes(aln)
  roll <- function(x) as.numeric(stats::filter(ifelse(is.na(x), 1, x), rep(1 / window, window), sides = 2))
  pos <- seq_len(ncol(aln))
  panels <- c("Agreement between the sequences (%)", "Sequences that cover this position")
  df <- rbind(data.frame(Position = pos, Value = 100 * roll(a$agree), Panel = panels[1]),
              data.frame(Position = pos, Value = a$covered, Panel = panels[2]))
  df$Panel <- factor(df$Panel, levels = panels)
  df <- df[!is.na(df$Value), ]
  ggplot(df, aes(x = Position, y = Value)) +
    geom_area(fill = "#F4A261", alpha = 0.55, colour = "#D97B28", linewidth = 0.5) +
    facet_wrap(~Panel, ncol = 1, scales = "free_y") +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = "Position in the alignment", y = NULL,
         caption = sprintf("Agreement is averaged over %d positions. Dips are the variable regions of the gene:\nthey carry the information that separates species.", window)) +
    theme_minimal(base_size = 11) +
    theme(strip.text = element_text(face = "bold", hjust = 0), panel.grid.minor = element_blank(),
          plot.caption = element_text(colour = "grey35", hjust = 0))
}

# ---- pictures to keep: SVG, PDF, PNG, TIFF -------------------------------------------------------
# SVG and PDF are drawn with lines and letters (sharp at any size); PNG and TIFF are pictures of
# dots at the resolution you choose (dpi).
TP_PICTURE_FORMATS <- c(svg = "svg", pdf = "pdf", png = "png", tiff = "tif")
TP_PICTURE_WHAT <- c("The tree, as shown above" = "tree", "Percent identity of every pair" = "identity",
                     "The alignment" = "alignment", "Agreement along the gene" = "conservation")
TP_PICTURE_DPI <- c(300, 350, 600, 1200)
TP_PICTURE_MAX_PX <- 250e6                 # pixels in one picture at most (memory)
TP_PICTURE_MAX_W <- 120                    # cm
TP_PICTURE_MAX_H <- 250                    # cm: a tree of 300 sequences needs about 130 cm at 8 pt

# Height in cm that gives every name of the tree room at this text size
tp_picture_height <- function(what, n_tips, view = "phylogram", text_pt = 8, w_cm = 17.4, n_legend = 0, space = 1) {
  line_cm <- text_pt * 1.5 / 72 * 2.54 * if (identical(what, "tree")) space else 1
  legend_cm <- if (n_legend > 0) (ceiling(n_legend / 4) * 1.45 + 0.9) * text_pt / 72 * 2.54 else 0
  h <- switch(what,
              tree = if (view %in% c("fan", "unrooted")) w_cm + legend_cm else n_tips * line_cm + 2 + legend_cm,
              identity = max(9, n_tips * line_cm * 1.25 + 6),
              alignment = max(7, n_tips * line_cm + 5),
              conservation = 10)
  round(min(TP_PICTURE_MAX_H, max(5, h)), 1)
}

# Is this size possible? list(ok, text, px)
tp_picture_check <- function(format, w_cm, h_cm, dpi) {
  if (!is.finite(w_cm) || !is.finite(h_cm) || w_cm < 3 || h_cm < 3 || w_cm > TP_PICTURE_MAX_W || h_cm > TP_PICTURE_MAX_H)
    return(list(ok = FALSE, text = sprintf("The width must be between 3 and %d cm, the height between 3 and %d cm.", TP_PICTURE_MAX_W, TP_PICTURE_MAX_H),
                px = c(NA, NA)))
  if (!format %in% c("png", "tiff")) return(list(ok = TRUE, text = "", px = c(NA, NA)))
  px <- round(c(w_cm, h_cm) / 2.54 * dpi)
  if (prod(px) > TP_PICTURE_MAX_PX)
    return(list(ok = FALSE, px = px, text = sprintf("That would be %s x %s pixels - too big. Choose fewer dpi or a smaller size.",
                                                    format(px[1], big.mark = ","), format(px[2], big.mark = ","))))
  list(ok = TRUE, text = "", px = px)
}

# Opens the drawing device for one picture file
tp_picture_device <- function(file, format, w_cm, h_cm, dpi = 350, bg = "white") {
  w_in <- w_cm / 2.54; h_in <- h_cm / 2.54
  px <- round(c(w_in, h_in) * dpi)   # the pixels that are shown on the page, exactly
  cairo <- isTRUE(capabilities("cairo"))
  switch(format,
         svg = {
           if (!cairo) stop("This R cannot write SVG (it has no cairo graphics). Choose PDF: it is drawn with lines too.", call. = FALSE)
           grDevices::svg(file, width = w_in, height = h_in, bg = bg, pointsize = 12)
         },
         pdf = if (cairo) grDevices::cairo_pdf(file, width = w_in, height = h_in, bg = bg, pointsize = 12) else
           grDevices::pdf(file, width = w_in, height = h_in, bg = bg, pointsize = 12, useDingbats = FALSE),
         png = do.call(grDevices::png, c(list(filename = file, width = px[1], height = px[2], units = "px", res = dpi, bg = bg, pointsize = 12),
                                         if (cairo) list(type = "cairo"))),
         tiff = do.call(grDevices::tiff, c(list(filename = file, width = px[1], height = px[2], units = "px", res = dpi, bg = bg, pointsize = 12,
                                                compression = "lzw"), if (cairo) list(type = "cairo"))),
         stop("Unknown picture format.", call. = FALSE))
}

# The tree's identity matrix and alignment under the names you gave (unique, for the charts)
tp_style_named <- function(obj, style) {
  labs <- rownames(obj$aln)
  shown <- if (is.null(style)) labs else tp_tree_style_for(style, labs)$name
  shown <- make.unique(shown, sep = " #")
  aln <- obj$aln; rownames(aln) <- shown
  idm <- obj$identity[labs, labs, drop = FALSE]; dimnames(idm) <- list(shown, shown)
  list(aln = aln, identity = idm, map = stats::setNames(shown, labs))
}

# One picture: the tree as shown, or one of its charts
tp_tree_picture <- function(obj, file, what = "tree", format = "svg", w_cm = 17.4, h_cm = NA, dpi = 350, bg = "white",
                            text_pt = 8, view = "phylogram", root = "midpoint", show_boot = TRUE, style = NULL) {
  what <- if (what %in% TP_PICTURE_WHAT) what else "tree"
  rooted <- tp_root_tree(obj$tree, root)
  n_leg <- if (is.null(style)) 0 else NROW(tp_style_legend(style, tp_tree_style_for(style, obj$tips$Label)$key))
  if (is.na(h_cm)) h_cm <- tp_picture_height(what, nrow(obj$tips), view, text_pt, w_cm, n_leg, tp_draw_fit(style$draw)$space)
  chk <- tp_picture_check(format, w_cm, h_cm, dpi)
  if (!chk$ok) stop(chk$text, call. = FALSE)
  tp_picture_device(file, format, w_cm, h_cm, dpi, bg)
  on.exit(grDevices::dev.off())
  if (what == "tree") {
    tp_plot_tree(rooted, obj$tips, view, show_boot = show_boot, cex = text_pt / 12, style = style)
  } else {
    nm <- tp_style_named(obj, style)
    ord <- unname(nm$map[tp_tip_order(rooted)])
    g <- switch(what, identity = tp_plot_identity(nm$identity, ord), alignment = tp_plot_alignment(nm$aln, ord),
                conservation = tp_plot_conservation(obj$aln))
    print(g + ggplot2::theme(text = ggplot2::element_text(size = text_pt)))
  }
  invisible(list(file = file, w_cm = w_cm, h_cm = h_cm, px = chk$px))
}

# Can this file be written now? (On Windows a file that is open in another program cannot.)
tp_file_writable <- function(f) {
  tryCatch({ con <- suppressWarnings(file(f, "wb")); close(con); TRUE }, error = function(e) FALSE)
}

# A file name that says what the picture is
tp_picture_name <- function(prefix, method, what, view, format, dpi) {
  part <- if (what == "tree") view else what
  paste0(prefix, "_TreePicture_", toupper(method), "_", part, if (format %in% c("png", "tiff")) paste0("_", dpi, "dpi") else "",
         ".", TP_PICTURE_FORMATS[[format]])
}

# ---- the whole job in one call ------------------------------------------------------------
# rows: data.frame(Key, Label, Kind, Group, Genus, Sequence) - samples first
tp_tree_run <- function(rows, method = "nj", model = "K80", boot = 0, min_shared = 300, revcomp = NULL,
                        on_step = function(text) NULL) {
  if (nrow(rows) < 3) stop("A tree needs at least 3 sequences. Choose more samples, or add type strains.", call. = FALSE)
  if (nrow(rows) > TP_TREE_MAX)
    stop(sprintf("%d sequences are too many for one tree here (limit %d). Choose one group or a few genera.", nrow(rows), TP_TREE_MAX), call. = FALSE)
  if (method == "ml" && nrow(rows) > TP_TREE_MAX_ML)
    stop(sprintf("Maximum likelihood with %d sequences would take very long here (limit %d). Use neighbor-joining, or choose fewer sequences.", nrow(rows), TP_TREE_MAX_ML), call. = FALSE)
  seqs <- stats::setNames(rows$Sequence, rows$Label)
  is_ref <- rows$Kind == "ref"
  if (any(is_ref) && any(!is_ref) && !is.null(revcomp)) seqs[is_ref] <- tp_orient(seqs[is_ref], seqs[!is_ref][1], revcomp)
  on_step(sprintf("Lining up %d sequences ...", length(seqs)))
  aln <- tp_align(seqs)
  dr <- tp_drop_low_overlap(aln, min_shared)
  aln <- dr$aln
  if (nrow(aln) < 3) stop("Too few sequences share enough bases for a tree.", call. = FALSE)
  sh <- tp_shared(aln)
  diag(sh) <- NA
  on_step(if (method == "ml") "Searching for the most likely tree (this is the slow part) ..." else
          if (boot > 0) sprintf("Building the tree and repeating it %d times (bootstrap) ...", boot) else "Building the tree ...")
  built <- tp_build_tree(aln, method, model, boot)
  if (!"ID" %in% names(rows)) rows$ID <- rows$Key
  if (!"Name" %in% names(rows)) rows$Name <- ""
  tips <- rows[match(rownames(aln), rows$Label), c("Key", "Label", "Kind", "Group", "Genus", "ID", "Name")]
  rownames(tips) <- NULL
  idm <- tp_identity(aln)
  off <- idm; diag(off) <- NA
  w <- which(off == min(off, na.rm = TRUE), arr.ind = TRUE)[1, ]
  c(built, list(aln = aln, tips = tips, dropped = dr$dropped, identity = idm,
                lowest = list(a = rownames(idm)[w[1]], b = colnames(idm)[w[2]], value = off[w[1], w[2]]),
                min_shared_seen = min(sh, na.rm = TRUE), min_shared = min_shared, sites = ncol(aln),
                made = format(Sys.time(), "%Y-%m-%d %H:%M")))
}

tp_method_name <- function(m) c(nj = "neighbor-joining", upgma = "UPGMA", ml = "maximum likelihood")[[m]]

tp_tree_methods_text <- function(obj) {
  v <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "?")
  n_s <- sum(obj$tips$Kind == "sample"); n_r <- sum(obj$tips$Kind == "ref")
  how <- if (obj$method == "ml")
    sprintf("A maximum-likelihood tree was estimated with phangorn %s (Schliep 2011) under the GTR+G model (four rate classes), starting from a neighbor-joining tree and using nearest-neighbour interchanges.", v("phangorn"))
  else sprintf("Pairwise distances were calculated with ape %s (Paradis & Schliep 2019) using the %s model with pairwise deletion of gaps, and a %s tree was built%s.",
               v("ape"), names(TP_TREE_MODELS)[match(obj$model, TP_TREE_MODELS)],
               if (obj$method == "nj") "neighbor-joining (Saitou & Nei 1987)" else "UPGMA",
               if (obj$method == "upgma") sprintf(" with phangorn %s", v("phangorn")) else "")
  c("PHYLOGENETIC TREE - METHODS (a starting point: read it, check it, put it in your own words)", "",
    paste(sprintf("%d sample sequence(s)%s were aligned with DECIPHER %s (AlignSeqs; Wright 2016).", n_s,
                  if (n_r) sprintf(" and %d reference sequence(s) from NCBI (the best BLAST hits of the samples)", n_r) else "", v("DECIPHER")),
          sprintf("The alignment had %d positions; every pair of sequences shared at least %d of them.", obj$sites, obj$min_shared_seen),
          if (length(obj$dropped)) sprintf("%d sequence(s) sharing fewer than %d positions with others were left out.", length(obj$dropped), obj$min_shared),
          how,
          if (obj$boot > 0) sprintf("Branch support was assessed with %d bootstrap replicates (Felsenstein 1985); values are percentages.", obj$boot),
          "The tree was rooted at the midpoint of its longest path for display.",
          sprintf("Trees were made with TaxaPeak %s (R %s).", TP_VERSION, getRversion())),
    "", "Remember: this is a tree of one gene (16S rRNA), often from partial sequences. It shows which sequences are similar; it does not replace the naming rules.",
    "", "REFERENCES",
    "Felsenstein J (1985). Confidence limits on phylogenies: an approach using the bootstrap. Evolution 39:783-791.",
    "Kimura M (1980). A simple method for estimating evolutionary rates of base substitutions. J Mol Evol 16:111-120.",
    "Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. Bioinformatics 35:526-528.",
    "Saitou N, Nei M (1987). The neighbor-joining method. Mol Biol Evol 4:406-425.",
    "Schliep KP (2011). phangorn: phylogenetic analysis in R. Bioinformatics 27:592-593.",
    "Wright ES (2016). Using DECIPHER v2.0 to analyze big biological sequence data in R. The R Journal 8:352-359.")
}

# Tree order of the tips (top to bottom as drawn)
tp_tip_order <- function(tree) {
  is_tip <- tree$edge[, 2] <= length(tree$tip.label)
  rev(tree$tip.label[tree$edge[is_tip, 2]])
}

# Newick, aligned FASTA, identity table, PDF (phylogram, cladogram, charts), a methods text and
# the names and groups. With `style`, everything uses your names, groups and colours.
# Names as they go into the Newick and FASTA files: no spaces, brackets, commas, colons, semicolons or quotes
# (Newick uses them), and no name twice ("A B" and "A_B" would otherwise both become "A_B")
tp_file_labels <- function(x) {
  x <- gsub("^[[:space:](]+", "", x); x <- gsub("[[:space:])]+$", "", x)
  x <- gsub("[[:space:]]+", "_", x); x <- gsub("[][(),:;'\"]", "-", x)
  x[!nzchar(x)] <- "sequence"
  make.unique(x, sep = "_")
}

tp_tree_write <- function(obj, out_dir, prefix, style = NULL) {
  base <- file.path(out_dir, paste0(prefix, "_Tree"))
  rooted <- tp_root_tree(obj$tree, "midpoint")
  files <- c(newick = paste0(base, "_", toupper(obj$method), ".nwk"), fasta = paste0(base, "_alignment.fasta"),
             identity = paste0(base, "_identity_matrix.csv"), pdf = paste0(base, ".pdf"), methods = paste0(base, "_methods.txt"),
             names = paste0(base, "_names_groups.csv"))
  nm <- tp_style_named(obj, style)
  labs <- rownames(obj$aln)
  in_files <- stats::setNames(tp_file_labels(unname(nm$map[labs])), labs)   # the same names in the Newick and the FASTA file
  out_tree <- rooted
  out_tree$tip.label <- unname(in_files[rooted$tip.label])
  ape::write.tree(out_tree, files[["newick"]])
  writeLines(paste0(">", unname(in_files[labs]), "\n", apply(nm$aln, 1, paste, collapse = "")), files[["fasta"]])
  utils::write.csv(round(nm$identity, 2), files[["identity"]])
  writeLines(tp_tree_methods_text(obj), files[["methods"]])
  st <- if (is.null(style)) NULL else tp_tree_style_for(style, obj$tips$Label)
  utils::write.csv(data.frame(Name_in_tree = unname(nm$map[obj$tips$Label]), Name_in_Newick_and_FASTA = unname(in_files[obj$tips$Label]),
                              Built_as = obj$tips$Label,
                              Kind = ifelse(obj$tips$Kind == "ref", "reference", "sample"),
                              Group = if (is.null(st)) obj$tips$Group else style$groups$Name[match(st$key, style$groups$Key)],
                              Colour = if (is.null(st)) tp_tip_colors(obj$tips) else st$colour, stringsAsFactors = FALSE),
                   files[["names"]], row.names = FALSE, fileEncoding = "UTF-8")
  n <- nrow(obj$aln)
  h <- max(7, 0.21 * n + 2)
  # cairo's PDF writes any letters of your names (not only Western ones)
  open_pdf <- function(f) if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf(f, width = 11, height = h, onefile = TRUE) else
    grDevices::pdf(f, width = 11, height = h)
  if (!tp_file_writable(files[["pdf"]]))       # the old PDF is open in a viewer
    files[["pdf"]] <- sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), files[["pdf"]])
  open_pdf(files[["pdf"]])
  tryCatch({
    what <- sprintf("%s tree, %s, %d sequences%s", tp_method_name(obj$method), obj$model, n,
                    if (obj$boot > 0) sprintf(", bootstrap %d (red numbers, %% - shown from 50)", obj$boot) else "")
    tp_plot_tree(rooted, obj$tips, "phylogram", title = paste("Phylogram:", what), style = style)
    tp_plot_tree(rooted, obj$tips, "cladogram", title = paste("Cladogram (branching order only):", what), style = style)
    ord <- unname(nm$map[tp_tip_order(rooted)])
    print(tp_plot_identity(nm$identity, ord))
    print(tp_plot_alignment(nm$aln, ord))
    print(tp_plot_conservation(obj$aln))
  }, finally = grDevices::dev.off())
  files
}

# ---- lessons of the Tree page ----------------------------------------------------------------
TP_TREE_LESSONS <- list(
  list(title = "What a tree shows - and what it does not",
       paras = c("A tree is a picture of similarity. Sequences that sit on neighbouring twigs are more alike than sequences on distant branches. The tree is built only from the sequences you put in.",
                 "It is a tree of ONE gene (16S rRNA), often from part of that gene. Species that 16S cannot separate will sit together on the tree as well. A tree does not replace the naming rules of step 4; it lets you see them.")),
  list(title = "Why add type strains?",
       paras = c("A type strain is the official reference culture of a species. Its 16S sequence is the yardstick the species is measured against.",
                 "With only your samples, the tree shows who is similar to whom. With type strains in it, the tree also shows what they are similar to: a sample that sits right next to one type strain, away from the others, has a clear name. A sample that sits between several type strains cannot be named to species.")),
  list(title = "Phylogram or cladogram?",
       paras = c("Both show the same tree. In a PHYLOGRAM the length of a branch shows how much the sequence changed (see the scale bar: 0.01 = 1 change per 100 bases). Long branches mean many differences - or many errors in a poor read.",
                 "A CLADOGRAM shows only the branching order: who groups with whom. All tips are lined up, so it is easier to read, but the branch lengths mean nothing.")),
  list(title = "Three ways to build a tree",
       paras = c("NEIGHBOR-JOINING (NJ) turns the differences between all pairs into distances and joins the closest pairs step by step. It is fast and is the usual first tree for 16S data.",
                 "UPGMA is the simplest clustering. It assumes that all lineages change at the same speed (a 'molecular clock'). Bacteria often break that rule, so use it to learn, not to publish.",
                 "MAXIMUM LIKELIHOOD (ML) tries many trees and keeps the one that makes your sequences most probable under a model of how DNA changes. It is slower and usually the most trusted of the three.",
                 "If the three methods agree about a group, you can trust that group more.")),
  list(title = "Bootstrap numbers",
       paras = c("How sure is a branch? The bootstrap builds the tree again many times, each time from a random re-draw of the alignment columns. The number at a branch is the percentage of those trees that contain the same group.",
                 "Values of 70 or more are commonly read as support (Hillis & Bull 1993); below 50 the group is little better than a guess, so those numbers are not shown. Very similar sequences give low numbers: there are too few differences to decide the order.")),
  list(title = "Different lengths, different regions",
       paras = c("Your sequences are not all the same piece of the gene: a forward-only read covers the start, a reverse-only read the end. Two sequences can only be compared over the bases they share.",
                 "If two sequences share only a short stretch, their distance is noisy. TaxaPeak therefore leaves out sequences that share fewer bases with others than the number you set (300 is a rule of thumb, not a published limit) and tells you which ones."))
)
TP_TREE_QUIZ <- list(question = "On a cladogram, sample A has a much longer branch than sample B. What does that tell you?",
                     options = c("A changed more than B", "A is older than B", "Nothing - a cladogram shows only the branching order", "A has more sequencing errors"),
                     correct = 3L,
                     explanation = "Branch lengths carry meaning only in a phylogram. In a cladogram the lines are drawn so that the tips line up.")
