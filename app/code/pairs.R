# =============================================================================
#  TaxaPeak - understanding pairs (Files page, "Make pairs yourself").
#
#  The pipeline reads sample and direction from file names with four patterns
#  (F12..., 12F..., <name>_<primer>, ..._PCR_<id>_<primer>). For the reads it does
#  not understand, TaxaPeak reads the names itself, the way other Sanger tools do:
#   - like MicroSeq, the direction is any word or primer name that means forward or
#     reverse (F / R, fwd / rev, forward / reverse, 27F, 1492R, fD1, rP2, ITS1, ITS4,
#     M13F, LCO1490 ...), wherever it is in the name; what is left is the sample;
#   - like DNA Subway's "Auto Pair", two reads pair when their names are the same apart
#     from that word (and, if needed, a well such as A01 / B01 or a long number);
#   - what sequencers add to a name is not part of the sample: the date and everything
#     after it (time, capillary, run protocol: ...2025-11-03-16-55-020116-55-02StdSeq50_POP7_Z),
#     a copy mark ("(2)", " - Copy"), a well;
#   - words and letters glued to digits are taken apart: Swab12F = Swab12 + F.
#  Words you teach TaxaPeak by pairing reads yourself are added and remembered on this
#  computer (pair_words.json in your own user profile; only the words). The way you
#  paired (which part of the name is the direction, which the sample) is used for the
#  other reads of the session. A read that finds no partner is suggested as a sample of
#  one read. Nothing is paired without your click.
#  The sequence check: once every trace has been read, the forward and reverse read
#  of each sample are aligned. Reads of one sample overlap and agree.
# =============================================================================

TP_PRIMERS_F <- c("27F", "8F", "9F", "63F", "338F", "341F", "357F", "515F", "518F", "533F", "785F", "799F", "926F", "968F", "1114F",
                  "U515F", "27FB", "27FYM", "F27", "F8", "E8F", "E9F", "FD1", "FD2", "BSF8", "PA", "M13F", "M13FWD", "M1321",
                  "ITS1", "ITS1F", "ITS3", "ITS5", "ITS86F", "NL1", "NS1", "NS3", "NS5", "NS7", "LR0R", "V3F",
                  "LCO1490", "JGLCO1490", "RBCLAF", "MATK390F", "MATKXF")
TP_PRIMERS_R <- c("1492R", "1391R", "1392R", "1387R", "1401R", "1406R", "1510R", "1522R", "1525R", "1541R", "1100R", "1055R",
                  "926R", "907R", "806R", "805R", "785R", "534R", "519R", "518R", "R1492", "R1391", "U1492R", "RD1", "RP1", "RP2",
                  "BSR1541", "PH", "M13R", "M13REV", "M13RV", "ITS2", "ITS4", "ITS4B", "NL4", "NS2", "NS4", "NS6", "NS8",
                  "LR3", "LR5", "LR7", "HCO2198", "JGHCO2198", "RBCLAR", "MATK1326R", "MATKMALP")
TP_NOISE_WORDS <- "^(STDSEQ|RAPIDSEQ|FASTSEQ|LONGSEQ|SHORTSEQ|SEQ|POP|BDTV|BDX|ABI|AB|KB|XL|TRIMMED|COPY|KOPIE|COPIE)[0-9]*$"
TP_WORDS_MAX <- 200        # words remembered at most

# Direction of name parts: "F", "R" or NA. `learned`: named c(WORD = "F"/"R")
tp_word_dir <- function(tok, learned = character(0)) {
  u <- toupper(gsub("[^A-Za-z0-9]", "", tok))
  out <- rep(NA_character_, length(u))
  out[grepl("^(F|FW|FWD|FOR|FORW|FWRD|FORWARD|PF)[0-9]?$", u)] <- "F"      # "F12" is left alone: F of sample 12
  out[grepl("^(R|RV|REV|RVS|REVERSE|PR)[0-9]?$", u)] <- "R"
  out[grepl("^U?[0-9]{1,4}F$", u)] <- "F"
  out[grepl("^U?[0-9]{1,4}R$", u)] <- "R"
  out[u %in% TP_PRIMERS_F] <- "F"
  out[u %in% TP_PRIMERS_R] <- "R"
  hit <- u %in% names(learned)
  out[hit] <- unname(learned[u[hit]])
  out
}

# The part of a file name that can say something about the sample: without ".ab1", without a
# copy mark, and cut before a date (sequencers put the date, then the time, the capillary and
# the run protocol after the sample). A name that starts with the date keeps what follows it.
tp_name_core <- function(file) {
  x <- tools::file_path_sans_ext(basename(file))
  x <- sub("^(copy of|kopie von|copie de)[ _-]+", "", x, ignore.case = TRUE)
  x <- sub("[ ._-]*\\(([0-9]{1,3})\\)$", "", x)                                       # "(2)"
  x <- sub("[ ._-]+(copy|kopie|copie)([ ._-]*\\(?[0-9]{1,3}\\)?)?$", "", x, ignore.case = TRUE)
  # 2025-11-03 (also glued to a sample number: F122025-11-03), 2025_11_03, 2025.11.03, or 20251103 on its own
  date <- "(?:19|20)[0-9]{2}(?:-[01][0-9]-[0-3][0-9]|_[01][0-9]_[0-3][0-9]|\\.[01][0-9]\\.[0-3][0-9])|(?<![0-9])(?:19|20)[0-9]{2}(?:0[1-9]|1[0-2])(?:0[1-9]|[12][0-9]|3[01])(?![0-9])"
  d <- regexpr(date, x, perl = TRUE)
  if (d > 0) {
    before <- substr(x, 1, d - 1)
    if (grepl("[A-Za-z0-9]", before)) x <- before else {
      after <- substr(x, d + attr(d, "match.length"), nchar(x))
      after <- sub("^[-_. T]?[0-2][0-9][-_.:]?[0-5][0-9](?:[-_.:]?[0-5][0-9])?(?:[-_.][0-9]{1,3})?", "", after, perl = TRUE)  # time
      x <- after
    }
  }
  sub("([_ .-])[A-Pa-p](0?[1-9]|1[0-9]|2[0-4])[_ .-][0-9]{1,3}$", "", x)   # a well and capillary at the end: _A01_001
}

# Words of a name (between separators). A word that is not a known name part is taken apart
# where letters and digits meet: "Swab12F" -> "Swab" "12" "F". Returns data.frame(tok, word)
# with the number of the word each part came from.
tp_name_words <- function(file) {
  w <- strsplit(tp_name_core(file), "[^A-Za-z0-9]+")[[1]]
  w <- w[nzchar(w)]
  if (!length(w)) return(data.frame(tok = character(0), word = integer(0), camel = logical(0), stringsAsFactors = FALSE))
  out <- lapply(seq_along(w), function(i) {
    u <- toupper(w[i])
    keep <- !is.na(tp_word_dir(w[i])) || grepl(TP_NOISE_WORDS, u) || grepl("^[A-Pa-p](0?[1-9]|1[0-9]|2[0-4])$", w[i]) ||
      grepl("^[0-9]+$", w[i])
    parts <- if (keep) w[i] else regmatches(w[i], gregexpr("[A-Za-z]+|[0-9]+", w[i]))[[1]]
    # a direction word written on the end of another word: GoFw = Go + Fw, SampleRev = Sample + Rev
    camel <- FALSE
    parts <- unlist(lapply(parts, function(x) {
      m <- regmatches(x, regexec("^([A-Za-z]*[a-z])(Fwd|Fw|Forward|For|Rev|Rv|Reverse)$", x))[[1]]
      if (length(m) == 3) { camel <<- TRUE; m[2:3] } else x
    }))
    data.frame(tok = parts, word = i, camel = camel && length(parts) == 2 && grepl("^[A-Za-z]+$", parts[1]), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

# Parts of a file name, as a plain vector (used for learning and for the shape of names)
tp_pair_tokens <- function(file) tp_name_words(file)$tok

# Parts that differ between the two reads of one sample without saying anything about
# the sample: a well (A01, H12), a long number (time stamp, run or capillary number), a
# word a sequencer adds (StdSeq50, POP7)
tp_noise_token <- function(tok) grepl("^[A-Pa-p](0?[1-9]|1[0-9]|2[0-4])$", tok) | grepl("^[0-9]{5,}$", tok) |
  grepl(TP_NOISE_WORDS, toupper(tok))

tp_pair_clean_label <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]", "", x)
  x <- gsub("_{2,}", "_", x)
  x <- gsub("-{2,}", "-", x)
  x <- sub("^[^A-Za-z0-9]+", "", x)
  x <- sub("[^A-Za-z0-9]+$", "", x)
  substr(x, 1, 40)
}

# The sample name from the parts that are left: parts of one word stay together ("Swab12"),
# words are joined with "-"; a number loses its leading zeros
tp_name_from_parts <- function(tok, word) {
  if (!length(tok)) return("")
  nm <- paste(vapply(split(tok, factor(word, levels = unique(word))), paste, "", collapse = ""), collapse = "-")
  if (grepl("^[0-9]+$", nm)) nm <- sub("^0+(?=[0-9])", "", nm, perl = TRUE)
  nm
}

# What a pair you made teaches: the direction words, and where in the name the direction
# and the sample are. NULL when nothing can be learned from it.
tp_pair_learn <- function(f_file, r_file, sample_name, learned = character(0)) {
  tf <- tp_pair_tokens(f_file); tr <- tp_pair_tokens(r_file)
  if (!length(tf) || length(tf) != length(tr)) return(NULL)
  d <- which(toupper(tf) != toupper(tr))
  if (!length(d)) return(NULL)
  known <- d[tp_word_dir(tf[d], learned) %in% "F" & tp_word_dir(tr[d], learned) %in% "R"]
  pos <- if (length(known)) known[1] else {
    plain <- d[!tp_noise_token(tf[d]) & !tp_noise_token(tr[d])]
    if (length(plain) == 1) plain else return(NULL)
  }
  if (nchar(tf[pos]) > 20 || nchar(tr[pos]) > 20) return(NULL)
  id_pos <- which(toupper(tf) == toupper(sample_name) & toupper(tr) == toupper(sample_name))
  id_pos <- setdiff(id_pos, d)
  words <- stats::setNames(c("F", "R"), toupper(c(tf[pos], tr[pos])))
  # the way of reading this teaches: a marker of the learned kind where the word was
  at <- tp_name_atoms(f_file)
  mk <- Filter(function(m) m$kind == "learned", tp_name_markers(at, c(learned, words)))
  sigs <- unlist(lapply(mk, function(m) c(paste("learned", "s", m$w, sep = ":"), paste("learned", "e", length(at$words) - m$w + 1, sep = ":"))))
  list(words = words,
       structure = list(n = length(tf), pos = pos, noise = setdiff(d, pos),
                        fwd = toupper(tf[pos]), rev = toupper(tr[pos]),
                        id_pos = if (length(id_pos)) id_pos[1] else NA_integer_, sigs = sigs))
}

# ---- reading names, folder by folder ------------------------------------------------------
# A name is cut into parts: runs of letters or of digits, inside the words between _ - . and
# spaces (F01 = F 01;  60F = 60 F;  S12_27F_A01 = S 12 | 27 F | A 01). A part or a word that says
# the direction is a "marker":
#   lead     F or R first in a word, before the number of the sample      F08      -> 8, forward
#   trail    F, R, Fw, Rev ... last in a word, after the sample            60F      -> 60, forward
#   word     a word of its own: F, R, fwd, rev, forward, reverse ...       S12_fwd  -> S12, forward
#   primer   a primer name: 27F, 1492R, ITS1, ITS4, fD1, M13F ...          S12_27F  -> S12, forward
#   learned  a word you taught TaxaPeak by pairing two reads yourself      S12.top  -> S12, forward
# A name can often be read in more than one way (60F: primer "60F", or sample 60 + F). So the
# names of one folder are read together: every way of reading them (the kind of marker and the
# place of its word, counted from the start or from the end of the name) is tried on all of
# them, and the way that pairs the most reads - one forward and one reverse with the same rest of
# the name, never two of one direction - is the folder's way. Reads it leaves unpaired are read
# the next best way, and a read that finds no partner at all is read the way most likely for a
# single name. What is the same in both reads of a pair is the sample; what differs (a well,
# a capillary number) is not; a word that every name of the folder has (16S, PCR, a run code)
# is left out of the sample's name.

TP_DIR_ATOM_F <- c("F", "FW", "FWD", "FOR", "FORWARD")
TP_DIR_ATOM_R <- c("R", "RV", "REV", "REVERSE")
TP_LABEL_WORDS <- "^(16S|18S|23S|28S|ITS|COI|COX1|RBCL|MATK|PREMIXED|PREMIX|PM|SANGER|SEQ|SEQUENCING|PCR|DNA|AMPLICON)$"
TP_KIND_PRIOR <- c(learned = 2, primer = 0.6, word = 0.5, lead = 0.4, trail = 0.3)
TP_KEY_WAYS <- c(all = 0.05, wells = 0.04, wells_after = 0.035, noise = 0.03, both = 0.02)
TP_READING_PATTERN <- "read by TaxaPeak"     # Name_Pattern of reads that use TaxaPeak's reading

tp_is_well <- function(x) grepl("^[A-Pa-p](0?[1-9]|1[0-9]|2[0-4])$", x)
tp_is_noise_word <- function(x) grepl("^[0-9]{5,}$", x) | grepl(TP_NOISE_WORDS, toupper(x))
tp_norm_part <- function(x) ifelse(grepl("^[0-9]+$", x), sub("^0+(?=[0-9])", "", x, perl = TRUE), toupper(x))
# a sample name as a key: case does not count, "08" is "8"
tp_name_key <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; tp_norm_part(x) }

# The parts of a name: list(a = parts, w = number of the word of each part, words)
tp_name_atoms <- function(file) {
  w <- strsplit(tp_name_core(file), "[^A-Za-z0-9]+")[[1]]
  w <- w[nzchar(w)]
  a <- character(0); wi <- integer(0)
  for (i in seq_along(w)) {
    p <- regmatches(w[i], gregexpr("[A-Za-z]+|[0-9]+", w[i]))[[1]]
    k <- length(p)
    # a direction written on the end of a word of letters: GoFw = Go + Fw, SampleRev, TubeF
    m <- regmatches(p[k], regexec("^([A-Za-z]*[a-z])(Fwd|Fw|Forward|For|Rev|Rv|Reverse|F|R)$", p[k], perl = TRUE))[[1]]
    if (length(m) == 3) p <- c(p[-k], m[2], m[3])
    a <- c(a, p); wi <- c(wi, rep(i, length(p)))
  }
  list(a = a, w = wi, words = w)
}

# Every marker of one name: list of list(kind, w, i, j (its parts), dir, text)
tp_name_markers <- function(at, learned = character(0)) {
  out <- list()
  for (k in seq_along(at$words)) {
    idx <- which(at$w == k)
    u <- toupper(at$words[k])
    d <- NA_character_; kind <- ""
    if (length(learned) && u %in% names(learned)) { d <- unname(learned[u]); kind <- "learned" }
    else if (u %in% TP_PRIMERS_F || grepl("^U?[0-9]{1,4}F$", u)) { d <- "F"; kind <- "primer" }
    else if (u %in% TP_PRIMERS_R || grepl("^U?[0-9]{1,4}R$", u)) { d <- "R"; kind <- "primer" }
    else if (grepl("^(F|FW|FWD|FOR|FORW|FWRD|FORWARD|PF)[0-9]?$", u)) { d <- "F"; kind <- "word" }
    else if (grepl("^(R|RV|REV|RVS|REVERSE|PR)[0-9]?$", u)) { d <- "R"; kind <- "word" }
    if (!is.na(d)) out[[length(out) + 1]] <- list(kind = kind, w = k, i = min(idx), j = max(idx), dir = d, text = at$words[k])
    if (length(idx) >= 2) {
      first <- toupper(at$a[idx[1]])
      if (first %in% c("F", "R") && grepl("^[0-9]+$", at$a[idx[2]]))
        out[[length(out) + 1]] <- list(kind = "lead", w = k, i = idx[1], j = idx[1], dir = first, text = at$a[idx[1]])
      l <- idx[length(idx)]
      last <- toupper(at$a[l])
      d2 <- if (last %in% TP_DIR_ATOM_F) "F" else if (last %in% TP_DIR_ATOM_R) "R" else NA_character_
      if (!is.na(d2)) out[[length(out) + 1]] <- list(kind = "trail", w = k, i = l, j = l, dir = d2, text = at$a[l])
    }
    if (length(idx) >= 3) {                       # F or R before a last number: S12F1 = S12 + F + 1
      mid <- idx[length(idx) - 1]
      u2 <- toupper(at$a[mid])
      if (u2 %in% c("F", "R") && grepl("^[0-9]+$", at$a[idx[length(idx)]]))
        out[[length(out) + 1]] <- list(kind = "trail", w = k, i = mid, j = mid, dir = u2, text = at$a[mid])
    }
  }
  out
}

# The words of a name once the marker is taken out. A label of letters with the direction on its
# end (GoFw) goes as a whole when the name has another word that is not a well or a number.
tp_name_rest <- function(at, m) {
  n <- length(at$a)
  grp <- at$w * 2L                                  # the parts after the marker in its own word become a word of their own
  behind <- seq_len(n) > m$j & at$w == m$w
  grp[behind] <- grp[behind] + 1L
  keep <- setdiff(seq_len(n), m$i:m$j)
  inw <- setdiff(which(at$w == m$w), m$i:m$j)
  if (m$kind == "trail" && length(inw) && all(inw < m$i) && all(grepl("^[A-Za-z]+$", at$a[inw]))) {
    others <- at$words[setdiff(unique(at$w), m$w)]
    if (any(!tp_is_well(others) & !tp_is_noise_word(others))) keep <- setdiff(keep, inw)
  }
  if (!length(keep)) return(list(words = character(0), after = logical(0)))
  f <- factor(grp[keep], levels = unique(grp[keep]))
  g <- as.integer(levels(f))
  list(words = unname(vapply(split(at$a[keep], f), paste, "", collapse = "")),
       after = (g %/% 2L > m$w) | (g %/% 2L == m$w & g %% 2L == 1L))
}

# The rest of a name as keys for pairing, one for each way of leaving words out: nothing, wells,
# wells after the marker, long numbers and sequencer words, or both
tp_name_keys <- function(words, after) {
  if (!length(words)) return(stats::setNames(rep("", length(TP_KEY_WAYS)), names(TP_KEY_WAYS)))
  nw <- tp_norm_part(words); wl <- tp_is_well(words); nz <- tp_is_noise_word(words)
  k <- function(drop) base::paste(nw[!drop], collapse = "|")
  c(all = k(rep(FALSE, length(words))), wells = k(wl), wells_after = k(wl & after), noise = k(nz), both = k(wl | nz))
}

# A sample name from the words of its reads: the words all of them have, then without words that
# every name of the folder has (`common`), wells and long numbers - as long as something is left.
# `well_col`: which words of the first read stand where every name of the folder has a well
# (A01, H12); NULL for a read on its own (then any well-like word may go: KD001_A01_27F -> KD001).
# So F2 in F2-1_27F stays: in that folder other names have R1 there, which is no well.
tp_name_label <- function(words_list, common = character(0), well_col = NULL) {
  W <- words_list[[1]]
  wl <- if (is.null(well_col)) tp_is_well(W) else (rep_len(well_col, length(W)) & tp_is_well(W))
  keep <- rep(TRUE, length(W))
  for (o in words_list[-1]) keep <- keep & toupper(W) %in% toupper(o)
  if (!any(keep)) keep[] <- TRUE
  W <- W[keep]; wl <- wl[keep]
  d <- toupper(W) %in% common
  if (length(W) > 1 && any(d) && !all(d)) { W <- W[!d]; wl <- wl[!d] }
  if (length(W) > 1 && any(wl) && !all(wl)) W <- W[!wl]
  d <- tp_is_noise_word(W)
  if (length(W) > 1 && any(d) && !all(d)) W <- W[!d]
  nm <- paste(W, collapse = "-")
  if (grepl("^[0-9]+$", nm)) nm <- sub("^0+(?=[0-9])", "", nm, perl = TRUE)
  tp_pair_clean_label(nm)
}

# Which places of the words hold a well in every name read one way (at least two names)
tp_well_columns <- function(ws) {
  m <- max(c(0L, lengths(ws)))
  vapply(seq_len(m), function(p) { v <- stats::na.omit(vapply(ws, function(w) if (length(w) >= p) w[p] else NA_character_, ""))
                                   length(v) >= 2 && all(tp_is_well(v)) }, TRUE)
}

# Read the names of one folder together.
# Returns list(reads = data.frame(dir, key, name, marker, kind, rule, paired), rules = list of
# list(id, sig, way, kind, markers, pairs, reads, example)). `prefer`: ways of reading (sig) to try first.
TP_READ_MEMO <- new.env()
tp_read_folder <- function(files, learned = character(0), prefer = character(0)) {
  memo <- if (length(files) > 20 && requireNamespace("openssl", quietly = TRUE))
    paste(as.character(openssl::md5(paste(c(files, "|", names(learned), unname(learned), "|", prefer), collapse = "\n"))), collapse = "") else ""
  if (nzchar(memo) && exists(memo, envir = TP_READ_MEMO, inherits = FALSE)) return(get(memo, envir = TP_READ_MEMO, inherits = FALSE))
  out <- tp_read_folder_now(files, learned, prefer)
  if (nzchar(memo)) {
    if (length(ls(TP_READ_MEMO)) >= 64) rm(list = ls(TP_READ_MEMO), envir = TP_READ_MEMO)
    assign(memo, out, envir = TP_READ_MEMO)
  }
  out
}
tp_read_folder_now <- function(files, learned = character(0), prefer = character(0)) {
  n <- length(files)
  reads <- data.frame(dir = rep(NA_character_, n), key = rep("", n), name = rep("", n), marker = rep("", n),
                      kind = rep("", n), rule = rep(0L, n), paired = rep(FALSE, n), stringsAsFactors = FALSE)
  if (!n) return(list(reads = reads, rules = list()))
  at <- base::lapply(files, tp_name_atoms)
  rest <- vector("list", n)
  nk <- length(TP_KEY_WAYS); ways <- names(TP_KEY_WAYS)
  parts <- vector("list", n)
  for (i in seq_len(n)) {
    mk <- tp_name_markers(at[[i]], learned)
    if (!length(mk)) { rest[[i]] <- list(); next }
    nw <- length(at[[i]]$words)
    rs <- base::lapply(mk, function(m) tp_name_rest(at[[i]], m))
    rest[[i]] <- rs
    kind <- vapply(mk, `[[`, "", "kind"); wpos <- vapply(mk, `[[`, 0L, "w")
    sigs <- as.vector(rbind(base::paste(kind, "s", wpos, sep = ":"), base::paste(kind, "e", nw - wpos + 1L, sep = ":")))
    parts[[i]] <- list(i = rep(i, length(mk) * 2L * nk), q = rep(seq_along(mk), each = 2L * nk), sig = rep(sigs, each = nk),
                       way = rep(ways, 2L * length(mk)), kind = rep(kind, each = 2L * nk), dir = rep(vapply(mk, `[[`, "", "dir"), each = 2L * nk),
                       key = unlist(base::lapply(rs, function(r) rep(tp_name_keys(r$words, r$after), 2L)), use.names = FALSE),
                       marker = rep(vapply(mk, `[[`, "", "text"), each = 2L * nk))
  }
  parts <- parts[!vapply(parts, is.null, TRUE)]
  C <- if (length(parts)) {
    col <- function(f) unlist(base::lapply(parts, `[[`, f), use.names = FALSE)
    data.frame(i = col("i"), q = col("q"), sig = col("sig"), way = col("way"), kind = col("kind"), dir = col("dir"),
               key = col("key"), marker = col("marker"), stringsAsFactors = FALSE)
  } else NULL
  if (!is.null(C)) C <- C[nzchar(C$key), , drop = FALSE]
  open <- rep(TRUE, n); rules <- list()
  label_common <- function(rows) {                 # words every read of a way of reading has
    if (length(unique(rows$key)) < 3) return(character(0))
    ws <- lapply(seq_len(nrow(rows)), function(k) toupper(rest[[rows$i[k]]][[rows$q[k]]]$words))
    common <- Reduce(intersect, ws)
    common[grepl(TP_LABEL_WORDS, common) | grepl("[0-9]", common)]
  }
  # 1. ways of reading that pair reads, best first
  while (!is.null(C) && any(open)) {
    D <- C[open[C$i], , drop = FALSE]
    if (!nrow(D)) break
    by <- split(seq_len(nrow(D)), base::paste(D$sig, D$way))
    best <- NULL; best_score <- 0
    for (ix in by) {
      key <- D$key[ix]; isF <- D$dir[ix] == "F"
      nF <- base::tapply(isF, key, sum); nR <- base::tapply(!isF, key, sum)
      pairs <- sum(nF == 1 & nR == 1)
      if (!pairs) next
      clash <- sum((nF > 1) * nF + (nR > 1) * nR)
      score <- 3 * pairs - 2 * clash + pairs * (2 * TP_KIND_PRIOR[[D$kind[ix[1]]]] + TP_KEY_WAYS[[D$way[ix[1]]]] +
                                                  if (D$sig[ix[1]] %in% prefer) 4 else 0)
      if (score > best_score + 1e-9) { best <- D[ix, , drop = FALSE]; best_score <- score }
    }
    if (is.null(best)) break
    nF <- tapply(best$dir == "F", best$key, sum); nR <- tapply(best$dir == "R", best$key, sum)
    good <- names(nF)[nF == 1 & nR == 1]
    take <- best[best$key %in% good, , drop = FALSE]
    id <- length(rules) + 1L
    common <- label_common(best)
    wcol <- tp_well_columns(lapply(seq_len(nrow(take)), function(z) rest[[take$i[z]]][[take$q[z]]]$words))
    for (k in good) {
      t <- take[take$key == k, , drop = FALSE]
      wl <- lapply(seq_len(nrow(t)), function(z) rest[[t$i[z]]][[t$q[z]]]$words)
      nm <- tp_name_label(wl, common, wcol[seq_along(wl[[1]])])
      reads[t$i, c("dir", "key", "marker", "kind")] <- t[, c("dir", "key", "marker", "kind")]
      reads$name[t$i] <- nm; reads$rule[t$i] <- id; reads$paired[t$i] <- TRUE
    }
    open[take$i] <- FALSE
    ex <- take[take$dir == "F", , drop = FALSE][1, ]
    rules[[id]] <- list(id = id, sig = best$sig[1], way = best$way[1], kind = best$kind[1],
                        markers = unique(take$marker[order(take$dir)]), mf = unique(take$marker[take$dir == "F"]),
                        mr = unique(take$marker[take$dir == "R"]), pairs = length(good), reads = nrow(take),
                        example = ex$i, common = common, wcol = wcol)
  }
  # 2. reads without a partner: the folder's kind of marker first, else the most likely one
  used_kinds <- vapply(rules, `[[`, "", "kind")
  by_read <- if (is.null(C)) list() else split(seq_len(nrow(C)), factor(C$i, levels = seq_len(n)))
  for (i in which(open)) {
    x <- if (is.null(C)) NULL else C[by_read[[i]], , drop = FALSE]
    if (is.null(x) || !nrow(x)) {
      w <- at[[i]]$words
      reads$name[i] <- if (length(w)) tp_name_label(list(w)) else ""
      reads$key[i] <- tp_name_key(reads$name[i])
      next
    }
    pr <- unname(TP_KIND_PRIOR[x$kind]) + ifelse(x$kind %in% used_kinds, 0.5, 0) + ifelse(x$sig %in% prefer, 4, 0) +
      unname(TP_KEY_WAYS[x$way]) / 10
    b <- x[order(-pr, x$sig)[1], ]
    rid <- 0L
    for (rl in rules) if (identical(rl$sig, b$sig) && identical(rl$way, b$way)) { rid <- rl$id; break }
    reads$dir[i] <- b$dir; reads$key[i] <- b$key; reads$marker[i] <- b$marker; reads$kind[i] <- b$kind; reads$rule[i] <- rid
    w1 <- rest[[i]][[b$q]]$words
    reads$name[i] <- if (rid > 0) tp_name_label(list(w1), rules[[rid]]$common, rules[[rid]]$wcol[seq_along(w1)]) else tp_name_label(list(w1))
  }
  list(reads = reads, rules = rules)
}

# The same for many reads of a scan table: each folder (or group, when pairs are made within
# groups) is read on its own. Returns the reads as data.frame(row, place, dir, key, name, marker,
# kind, rule, paired) and the ways of reading of each place.
tp_read_files <- function(files, rows, learned = character(0), pair_within = "folder", prefer = character(0)) {
  place <- if (identical(pair_within, "all")) files$Group else files$Folder
  out <- list(); ways <- list()
  for (p in unique(place[rows])) {
    j <- rows[place[rows] == p]
    r <- tp_read_folder(files$File[j], learned, prefer)
    out[[length(out) + 1]] <- cbind(data.frame(row = j, place = p, stringsAsFactors = FALSE), r$reads)
    ways[[p]] <- r$rules
  }
  reads <- if (length(out)) do.call(rbind, out) else
    data.frame(row = integer(0), place = character(0), dir = character(0), key = character(0), name = character(0),
               marker = character(0), kind = character(0), rule = integer(0), paired = logical(0), stringsAsFactors = FALSE)
  list(reads = reads, ways = ways)
}

# A way of reading in words, with the markers seen: "F or R first, then the sample",
# "the sample, then F/Fw or R/Rv", "the sample, and the primer (27F / 1492R)"
tp_name_way_text <- function(kind, mf = character(0), mr = character(0)) {
  one <- function(m) paste(utils::head(m[!duplicated(toupper(m))], 3), collapse = "/")
  f <- one(mf); r <- one(mr)
  pair <- if (nzchar(f) && nzchar(r)) paste(f, "/", r) else paste0(f, r)
  switch(kind,
         lead = "F or R first, then the sample",
         trail = sprintf("the sample, then %s", if (nzchar(f) && nzchar(r)) paste(f, "or", r) else "F or R"),
         word = sprintf("the sample, and the direction as a word of its own (%s)", pair),
         primer = sprintf("the sample, and the primer (%s)", pair),
         learned = sprintf("the way you paired reads yourself (%s)", pair),
         "no way of naming found")
}

# One read as TaxaPeak reads its name on its own: its direction (NA when no part says it), the
# rest of its name (key), a name for the sample
tp_pair_read_view <- function(file, learned = character(0), structures = list()) {
  at <- tp_name_atoms(file)
  if (!length(at$a)) return(NULL)
  r <- tp_read_folder(file, learned, tp_structure_sigs(structures))$reads
  list(dir = r$dir[1], word = r$marker[1], key = r$key[1], relaxed = r$key[1], name = r$name[1],
       how = if (identical(r$kind[1], "learned")) "learned" else "words")
}

# The ways of reading that pairs you made teach (for tp_read_folder's `prefer`)
tp_structure_sigs <- function(structures) unique(unlist(lapply(structures, function(s) s$sigs)))

# Suggested samples among reads that are in no sample yet: pairs whose names are the same apart
# from the direction, and reads that find no partner as samples of one read. Each folder is read
# as a whole (all its reads that may be used), so a read is read the way its folder is written.
# Returns data.frame(F, R (rows of files; NA = no such read), Name, Word_F, Word_R, How)
tp_pair_suggest <- function(files, cand, learned = character(0), structures = list(), pair_within = "folder", taken_names = NULL,
                            singles = TRUE) {
  none <- data.frame(F = integer(0), R = integer(0), Name = character(0), Word_F = character(0), Word_R = character(0),
                     How = character(0), stringsAsFactors = FALSE)
  if (!length(cand)) return(none)
  place <- if (identical(pair_within, "all")) files$Group else files$Folder
  free <- if ("Status" %in% names(files)) files$Status %in% TP_CHOICE_FREE else rep(TRUE, nrow(files))
  prefer <- tp_structure_sigs(structures)
  out <- list()
  how_of <- function(kind) if (identical(kind, "learned")) "the way you paired reads" else "names the same apart from the direction"
  for (p in unique(place[cand])) {
    mine <- cand[place[cand] == p]
    ctx <- union(which(place == p & free), mine)
    rd <- tp_read_folder(files$File[ctx], learned, prefer)$reads
    rd$row <- ctx
    rc <- rd[match(mine, ctx), , drop = FALSE]
    done <- integer(0)
    ok <- !is.na(rc$dir) & nzchar(rc$key)
    for (k in unique(rc$key[ok])) {
      i <- which(ok & rc$key == k)
      if (length(i) != 2 || !setequal(rc$dir[i], c("F", "R"))) next
      fi <- i[rc$dir[i] == "F"]; ri <- i[rc$dir[i] == "R"]
      out[[length(out) + 1]] <- data.frame(F = rc$row[fi], R = rc$row[ri], Name = rc$name[fi], Word_F = rc$marker[fi], Word_R = rc$marker[ri],
                                           How = how_of(rc$kind[fi]), stringsAsFactors = FALSE)
      done <- c(done, i)
    }
    if (singles) for (i in setdiff(seq_len(nrow(rc)), done)) {
      d <- if (is.na(rc$dir[i])) "F" else rc$dir[i]
      out[[length(out) + 1]] <- data.frame(F = if (d == "F") rc$row[i] else NA_integer_, R = if (d == "R") rc$row[i] else NA_integer_,
                                           Name = rc$name[i], Word_F = if (d == "F") rc$marker[i] else "", Word_R = if (d == "R") rc$marker[i] else "",
                                           How = if (is.na(rc$dir[i])) "no partner found; nothing in its name says forward or reverse, so it is taken as forward"
                                                 else "no partner found",
                                           stringsAsFactors = FALSE)
    }
  }
  if (!length(out)) return(none)
  out <- do.call(rbind, out)
  # names must be usable and different from each other and from the samples there are
  seen <- tolower(taken_names %||% character(0))
  for (i in seq_len(nrow(out))) {
    base <- out$Name[i]
    if (!nzchar(base) || !grepl("^[A-Za-z0-9]", base)) base <- "read"
    nm <- base; n <- 1
    while (tolower(nm) %in% seen) { n <- n + 1; nm <- paste0(substr(base, 1, 36), "-", n) }
    out$Name[i] <- nm; seen <- c(seen, tolower(nm))
  }
  home <- ifelse(is.na(out$F), out$R, out$F)
  out[order(is.na(out$F) | is.na(out$R), files$Folder[home], files$File[home]), , drop = FALSE]
}

# ---- the pipeline's reading, checked --------------------------------------------------------
# Every folder is read by TaxaPeak and compared with how the pipeline read the same names. Where
# TaxaPeak's reading pairs more reads (or makes fewer samples with two reads of one direction),
# its reading is offered for that folder. Returns list(
#   ways   = data.frame(kind, text, markers, folders, reads, pairs, example_file, example_reading),
#   places = data.frame(place, reads, agree, pipe_pairs, pipe_clash, tp_pairs, tp_clash, better, examples),
#   readings = data.frame(place, Rel_Path, Sample_ID, Direction, Way) for the places where TaxaPeak's reading is better,
#   unread = number of reads neither reads)
tp_name_check <- function(files, learned = character(0), pair_within = "folder", control_pattern = NULL) {
  free <- which(files$Status %in% TP_CHOICE_FREE)
  rr <- tp_read_files(files, free, learned, pair_within)
  rd <- rr$reads
  quality <- function(key, dir) {
    ok <- !is.na(key) & nzchar(key) & dir %in% c("F", "R")
    if (!any(ok)) return(c(pairs = 0, clash = 0))
    nF <- tapply(dir[ok] == "F", key[ok], sum); nR <- tapply(dir[ok] == "R", key[ok], sum)
    c(pairs = sum(nF == 1 & nR == 1), clash = sum((nF > 1) * nF + (nR > 1) * nR))
  }
  places <- list(); readings <- list()
  for (p in unique(rd$place)) {
    x <- rd[rd$place == p, , drop = FALSE]
    used <- files$Status[x$row] == "Used"
    pk <- ifelse(used, tp_name_key(files$Sample_ID[x$row]), NA_character_)
    pd <- ifelse(used, files$Direction[x$row], NA_character_)
    tk <- tp_name_key(x$name); td <- x$dir
    # a read agrees when TaxaPeak puts it with the same reads, in the same direction (the spelling of the name may differ)
    together <- function(key) vapply(seq_along(key), function(k) if (is.na(key[k])) "" else paste(sort(which(key == key[k])), collapse = ","), "")
    agree <- used & !is.na(td) & pd == td & together(ifelse(used, pk, NA)) == together(ifelse(used & !is.na(td), tk, NA))
    agree[is.na(agree)] <- FALSE
    qp <- quality(pk, pd); qt <- quality(ifelse(used, tk, NA_character_), ifelse(used, td, NA_character_))
    differ <- used & !agree
    better <- any(differ) && ((qt[["pairs"]] > qp[["pairs"]] && qt[["clash"]] <= qp[["clash"]]) ||
                                (qt[["pairs"]] >= qp[["pairs"]] && qt[["clash"]] < qp[["clash"]]))
    ex <- utils::head(which(differ), 3)
    examples <- paste(sprintf("%s: the pipeline read sample %s, %s; TaxaPeak reads sample %s, %s", files$File[x$row[ex]],
                              files$Sample_ID[x$row[ex]], ifelse(pd[ex] == "F", "forward", "reverse"), x$name[ex],
                              ifelse(is.na(td[ex]), "direction unknown", ifelse(td[ex] == "F", "forward", "reverse"))), collapse = "\n")
    places[[length(places) + 1]] <- data.frame(place = p, reads = sum(used), agree = sum(agree), pipe_pairs = qp[["pairs"]], pipe_clash = qp[["clash"]],
                                               tp_pairs = qt[["pairs"]], tp_clash = qt[["clash"]], better = better, examples = examples,
                                               stringsAsFactors = FALSE)
    if (better) {
      take <- used & !is.na(td) & nzchar(x$name)
      nm <- x$name[take]
      if (!is.null(control_pattern)) nm <- ifelse(grepl(control_pattern, nm, ignore.case = TRUE), paste0("S-", nm), nm)
      ways <- rr$ways[[p]]
      wtext <- vapply(x$rule[take], function(k) if (k > 0) tp_name_way_text(ways[[k]]$kind, ways[[k]]$mf, ways[[k]]$mr) else "the way most likely for this name", "")
      readings[[length(readings) + 1]] <- data.frame(place = p, Rel_Path = files$Rel_Path[x$row[take]], Sample_ID = nm, Direction = td[take],
                                                     Way = wtext, stringsAsFactors = FALSE)
    }
  }
  places <- if (length(places)) do.call(rbind, places) else NULL
  readings <- if (length(readings)) do.call(rbind, readings) else NULL
  # the ways of naming found, over all folders
  w <- list()
  for (p in names(rr$ways)) for (rl in rr$ways[[p]]) {
    x <- rd[rd$place == p & rd$rule == rl$id, , drop = FALSE]
    exrow <- rd$row[rd$place == p][rl$example]
    w[[length(w) + 1]] <- data.frame(kind = rl$kind, text = tp_name_way_text(rl$kind, rl$mf, rl$mr), place = p, reads = nrow(x), pairs = rl$pairs,
                                     example_file = files$File[exrow],
                                     example_reading = sprintf("sample %s, forward", rd$name[rd$row == exrow][1]), stringsAsFactors = FALSE)
  }
  ways <- if (length(w)) {
    w <- do.call(rbind, w)
    g <- split(w, w$text)
    do.call(rbind, lapply(g, function(z) data.frame(kind = z$kind[1], text = z$text[1], folders = length(unique(z$place)), reads = sum(z$reads),
                                                   pairs = sum(z$pairs), example_file = z$example_file[1], example_reading = z$example_reading[1],
                                                   stringsAsFactors = FALSE)))
  } else NULL
  if (!is.null(ways)) { ways <- ways[order(-ways$reads), , drop = FALSE]; rownames(ways) <- NULL }
  skipped <- files$Status[rd$row] == "Skipped: name not recognised"
  own <- skipped & !is.na(rd$dir)
  list(ways = ways, places = places, readings = readings, unread = sum(is.na(rd$dir) & skipped), tp_only = sum(own),
       own_reads = data.frame(Rel_Path = files$Rel_Path[rd$row[own]], Direction = rd$dir[own], Sample_ID = rd$name[own], stringsAsFactors = FALSE),
       singles = sum(!rd$paired & !is.na(rd$dir)))
}

# The scan table with TaxaPeak's reading for some reads (data.frame Rel_Path, Sample_ID, Direction, Way)
tp_apply_readings <- function(files, readings, pair_within = "folder") {
  if (is.null(readings) || !nrow(readings)) return(files)
  i <- match(readings$Rel_Path, files$Rel_Path)
  ok <- !is.na(i) & files$Status[i] %in% TP_CHOICE_FREE
  i <- i[ok]; r <- readings[ok, , drop = FALSE]
  files$Sample_ID[i] <- r$Sample_ID
  files$Direction[i] <- r$Direction
  files$Name_Pattern[i] <- paste0(TP_READING_PATTERN, ": ", r$Way)
  files$Status[i] <- "Used"
  files$Pair_Key[i] <- if (identical(pair_within, "folder")) paste(files$Folder[i], files$Sample_ID[i], sep = "||") else
    paste(files$Group[i], files$Sample_ID[i], sep = "||")
  files
}
tp_has_readings <- function(files) !is.null(files) && "Name_Pattern" %in% names(files) &&
  any(startsWith(files$Name_Pattern %||% "", TP_READING_PATTERN), na.rm = TRUE)

# ---- one name per sample ------------------------------------------------------------------
# A sample keeps its own name (the number in its file names, or the name you gave a pair).
# Where two samples have the same name, the folder each one is in is added; where that is the
# same too, the folder above it, and so on until the names differ:
#     1 (Inj1 2025-08-06)   1 (Inj1 2025-08-13)        12 (Run1/Plate1)   12 (Run2/Plate1)
# A time of day in a folder name is left out where the date alone already tells them apart.
tp_short_folder <- function(x) sub("((?:19|20)[0-9]{2}-[0-9]{2}-[0-9]{2})[-_ ][0-9]{2}[-_.][0-9]{2}[-_.][0-9]{2}(?:[-_.][0-9]{1,3})?",
                                   "\\1", x, perl = TRUE)

tp_unique_names <- function(id, folder) {
  id <- as.character(id); n <- length(id)
  if (!n) return(character(0))
  id[is.na(id) | !nzchar(id)] <- "?"
  folder <- as.character(folder); folder[is.na(folder)] <- ""
  parts <- lapply(strsplit(folder, "/", fixed = TRUE), function(p) p[nzchar(p) & p != "."])
  clash <- function(x) { k <- tolower(x); duplicated(k) | duplicated(k, fromLast = TRUE) }
  label <- function(i, k, short) {
    p <- utils::tail(parts[[i]], k)
    if (short) p <- tp_short_folder(p)
    if (k < 1 || !length(p)) id[i] else sprintf("%s (%s)", id[i], paste(p, collapse = "/"))
  }
  # how many folders each name needs (whole folder names)
  depth <- integer(n); out <- id
  repeat {
    grow <- which(clash(out) & depth < lengths(parts))
    if (!length(grow)) break
    depth[grow] <- depth[grow] + 1L
    out[grow] <- vapply(grow, function(i) label(i, depth[i], FALSE), "")
  }
  # the same with shortened folder names, wherever that keeps every name different
  short <- out
  short[depth > 0] <- vapply(which(depth > 0), function(i) label(i, depth[i], TRUE), "")
  keep_long <- clash(short) & !clash(out)
  short[keep_long] <- out[keep_long]
  out <- short
  # samples in the very same folder with the same name (should not happen): numbered
  same <- clash(out)
  if (any(same)) out[same] <- paste0(out[same], " #", stats::ave(seq_along(out[same]), tolower(out[same]), FUN = seq_along))
  out
}

# The results with a name for every sample (column Name in pairs and identification)
tp_add_names <- function(res) {
  p <- res$pairs
  if (is.null(p) || !nrow(p)) return(res)
  p$Name <- tp_unique_names(p$Sample_ID, p$Folder)
  res$pairs <- p
  id <- res$identification
  if (!is.null(id) && nrow(id)) {
    m <- match(id$Sample_Key, p$Sample_Key)
    id$Name <- ifelse(is.na(m), as.character(id$Sample_ID), p$Name[m])
    res$identification <- id
  }
  res
}

# ---- words remembered on this computer ---------------------------------------------
tp_pair_words_file <- function() {
  cfg <- Sys.getenv("TAXAPEAK_CONFIG_DIR", "")
  if (!nzchar(cfg)) cfg <- tools::R_user_dir("TaxaPeak", "config")
  file.path(cfg, "pair_words.json")
}
tp_pair_words_clean <- function(w) {
  if (!length(w)) return(character(0))
  w <- unlist(w)
  if (is.null(names(w))) return(character(0))
  keep <- grepl("^[A-Z0-9]{1,20}$", names(w)) & w %in% c("F", "R")
  w <- w[keep]
  w <- w[!duplicated(names(w), fromLast = TRUE)]
  utils::tail(w, TP_WORDS_MAX)
}
tp_pair_words_load <- function(file = tp_pair_words_file()) {
  if (!file.exists(file)) return(character(0))
  w <- tryCatch(jsonlite::read_json(file, simplifyVector = TRUE), error = function(e) NULL)
  tp_pair_words_clean(w)
}
tp_pair_words_save <- function(w, file = tp_pair_words_file()) {
  w <- tp_pair_words_clean(w)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  tryCatch({ jsonlite::write_json(as.list(w), file, auto_unbox = TRUE, pretty = TRUE); TRUE }, error = function(e) FALSE)
}

# ---- the sequence check -----------------------------------------------------------------
# Do the forward and the reverse read belong together? Uses the pipeline's own trimming and
# overlap alignment. Returns list(text, tone, overlap, identity)
tp_pair_check <- function(E, f_path, r_path, S, cache) {
  key <- paste("check", f_path, r_path, S$trim_window, S$trim_qv, S$min_overlap, S$min_overlap_identity, sep = "|")
  if (exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache, inherits = FALSE))
  rd <- function(p) if (exists(p, envir = cache, inherits = FALSE)) get(p, envir = cache, inherits = FALSE) else {
    x <- E$read_ab1(p); assign(p, x, envir = cache); x
  }
  f <- rd(f_path); r <- rd(r_path)
  out <- if (!isTRUE(f$ok) || !isTRUE(r$ok)) list(text = "a read could not be read", tone = "bad", overlap = NA, identity = NA) else {
    ft <- E$quality_trim(f$seq, f$qv, S$trim_window, S$trim_qv)
    rt <- E$quality_trim(r$seq, r$qv, S$trim_window, S$trim_qv)
    if (ft$length < 50 || rt$length < 50) list(text = "a read is too short to check", tone = "grey", overlap = NA, identity = NA) else {
      m <- E$merge_reads(ft, rt, S)
      if (isTRUE(m$merged)) list(text = sprintf("overlap %d bp, %s%% same", m$overlap, format(m$identity)), tone = "ok",
                                 overlap = m$overlap, identity = m$identity)
      else {
        d <- E$align_overlap(ft$seq, rt$seq)
        if (d$overlap >= 100 && d$identity >= 90)
          list(text = "R matches F without reversing - forward and reverse swapped?", tone = "bad", overlap = d$overlap, identity = d$identity)
        else list(text = "no overlap - the reads may be too short to meet", tone = "warn", overlap = m$overlap, identity = m$identity)
      }
    }
  }
  assign(key, out, envir = cache)
  out
}

# A name that can be used for a suggested pair: cleaned, not like a negative control, not taken
tp_pair_usable_name <- function(name, folder, group, rows, S) {
  base <- tp_pair_clean_name(tp_pair_clean_label(name))
  if (!nzchar(base) || !grepl("^[A-Za-z0-9]", base)) base <- "pair"
  if (grepl(S$control_pattern, base, ignore.case = TRUE)) base <- paste0("S-", base)
  base <- substr(base, 1, 36)
  for (cand in c(base, paste0(base, "-", 2:99))) if (!nzchar(tp_pair_name_problem(cand, folder, group, rows, S))) return(cand)
  NA_character_
}
