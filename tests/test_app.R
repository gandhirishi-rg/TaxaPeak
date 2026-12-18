# =============================================================================
#  TaxaPeak self-test (no browser needed).
#
#    Rscript tests/test_app.R                       checks that need no data
#    Rscript tests/test_app.R --input <folder>      ... plus a real run on your
#                                                   .ab1 files against a fake
#                                                   NCBI on this computer
#                                                   (needs Python 3; nothing is
#                                                   sent to NCBI)
#  Results of the run go to a temporary folder, not next to your data.
# =============================================================================

find_root <- function() {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  cands <- c(".", "..", if (length(arg)) dirname(dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", arg), fixed = TRUE)))))
  for (d in cands) if (file.exists(file.path(d, "app", "app.R"))) return(normalizePath(d, winslash = "/"))
  stop("Run this from the TaxaPeak folder (the one that contains app/).")
}
ROOT <- find_root()
lib <- file.path(ROOT, "library", paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor)))
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if ("--input" %in% args) args[match("--input", args) + 1] else ""

n_pass <- 0; n_fail <- 0
check <- function(desc, ok) {
  ok <- tryCatch(isTRUE(ok), error = function(e) { cat("        (", conditionMessage(e), ")\n", sep = ""); FALSE })
  if (ok) { n_pass <<- n_pass + 1; cat("  PASS  ", desc, "\n", sep = "") }
  else    { n_fail <<- n_fail + 1; cat("  FAIL  ", desc, "\n", sep = "") }
}

app <- file.path(ROOT, "app")
setwd(app)
Sys.setenv(TAXAPEAK_CONFIG_DIR = tempfile("tp_cfg_"), TAXAPEAK_RENVIRON = tempfile("tp_renviron_"))
source(file.path("code", "engine.R"))
source(file.path("code", "security.R"))
E <- suppressPackageStartupMessages(tp_load_engine(app))
suppressPackageStartupMessages(library(shiny))
for (f in c("guide.R", "run.R", "pairs.R", "blastlocal.R", "traces.R", "views.R", "tree.R", "ui.R", "server.R")) source(file.path("code", f))
S0 <- E$SETTINGS

cat("\n== 1. The pipeline inside the app is the published one ==\n")
check("engine is Sanger_Pipeline.R v2.2", any(grepl("SANGER 16S IDENTIFICATION PIPELINE  (v2.2)", readLines(file.path(app, "engine", "Sanger_Pipeline.R"), 5), fixed = TRUE)))
check("engine functions are loaded and nothing ran", is.function(E$main) && is.function(E$build_consensus) && !exists("results", envir = E, inherits = FALSE))
check("the engine never waits for the keyboard", isTRUE(E$.pipe$batch) && !E$is_asking())

cat("\n== 2. The numbers and their stop points ==\n")
for (id in names(TP_GUIDE)) {
  g <- TP_GUIDE[[id]]; def <- tp_slider_value(S0, id)
  check(sprintf("%-22s default %s is inside the safe range and on the slider", id, format(def)),
        tp_is_safe(id, def) && def >= g$min && def <= g$max && g$safe[1] >= g$min && g$safe[2] <= g$max)
}
check("every slider is a real pipeline setting", all(vapply(names(TP_GUIDE), function(id) tp_engine_name(id) %in% names(S0), TRUE)))
S1 <- tp_apply_sliders(S0, list(min_length = 600, id_species = 99.5, trim_qv = 25))
check("the length slider sets both length rules", S1$min_single_read == 600 && S1$min_consensus_for_blast == 600)
check("prefer_clean_pct follows the species threshold (100 - id_species)", isTRUE(all.equal(S1$prefer_clean_pct, 0.5)))
check("untouched settings keep the script's defaults", identical(tp_apply_sliders(S0, list())[names(S0)], S0))
check("stop points are detected", !tp_is_safe("trim_qv", 10) && !tp_is_safe("min_length", 450) && !tp_is_safe("tie_margin", 0.3) && tp_is_safe("id_species", 98.7))

cat("\n== 3. File-name patterns ==\n")
check("an empty custom pattern is fine", tp_check_pattern(E, "") == "")
check("a good custom pattern is accepted", tp_check_pattern(E, "^(?<id>[^_]+)_(?<dir>F|R)") == "")
check("a pattern without (?<dir>...) is refused", nzchar(tp_check_pattern(E, "^(?<id>[^_]+)_")))
check("a broken regular expression is refused", nzchar(tp_check_pattern(E, "^(?<id>[^_]+_(?<dir>F|R")))
check("paths are cleaned (quotes, backslashes, empty)", tp_path("") == "" && !grepl("\\\\|\"", tp_path('"C:\\data\\Input"')))

cat("\n== 4. Lessons come from the script ==\n")
L <- tp_lessons(E, S0)
is_q <- vapply(L, function(l) l$type == "quiz", TRUE)
check("at least 10 lessons and 3 quizzes are found", sum(!is_q) >= 10 && sum(is_q) >= 3)
check("every pipeline step 1-9 has a lesson", all(1:9 %in% vapply(L[!is_q], function(l) l$step, 0)))
check("quiz answers point at an existing option", all(vapply(L[is_q], function(q) q$correct >= 1 && q$correct <= length(q$options), TRUE)))
L2 <- tp_lessons(E, tp_apply_sliders(S0, list(trim_qv = 25)))
txt <- function(LL) paste(unlist(lapply(LL[!vapply(LL, function(l) l$type == "quiz", TRUE)], function(l) l$paras)), collapse = " ")
check("lesson text follows the chosen numbers (Q20 -> Q25)", grepl("at least Q20", txt(L), fixed = TRUE) && grepl("at least Q25", txt(L2), fixed = TRUE))

cat("\n== 5. Following a run ==\n")
con <- c("", " STEP 0  |  Checking that all R packages are installed", "  All packages loaded.",
         " STEP 1  |  Finding your .ab1 files", "    Found 34 .ab1 files in 5 folders.",
         " STEP 2  |  Working out sample IDs and read direction (F / R)",
         " STEP 3  |  Reading files and trimming low-quality ends",
         "\r    reading 1/34 (3%)   \r    reading 17/34 (50%)   ")
tmp <- tempfile(); writeLines(paste(con, collapse = "\n"), tmp, sep = "")
ln <- tp_read_console(tmp)
pr <- tp_parse_progress(ln, blast = TRUE)
check("step and sub-progress are read from the console", pr$step == 3 && grepl("file 17 of 34", pr$detail) && pr$frac > 0.06 && pr$frac < 0.16)
con2 <- c(con, "", " STEP 4  |  Merging forward + reverse reads (consensus and error correction)", "\r    merging 16/16 (100%)   ",
          " STEP 5  |  Saving sequences (FASTA) and the QC report", " STEP 6  |  Comparing sequences with NCBI (BLAST)",
          "    23 sequence(s) to BLAST in 3 request(s). This can take 3-18 minutes.",
          "    Request 2 of 3 (S0011, S0012)", "      submitted 10 sequence(s), RID ABC (NCBI estimate ~30 s)",
          "\r      waiting for NCBI ... 60 s   \r      waiting for NCBI ... 120 s   ")
writeLines(paste(con2, collapse = "\n"), tmp, sep = "")
pr2 <- tp_parse_progress(tp_read_console(tmp), blast = TRUE)
check("BLAST requests and waiting time are read", pr2$step == 6 && grepl("request 2 of 3", pr2$detail) && grepl("120 s", pr2$detail) && pr2$frac > 0.5 && pr2$frac < 0.9)
writeLines(paste(c(con2, "", "Error in main() : Input folder not found: X", "Execution halted"), collapse = "\n"), tmp, sep = "")
pr3 <- tp_parse_progress(tp_read_console(tmp), blast = TRUE)
check("an error message is picked up", grepl("Input folder not found", pr3$error) && !pr3$done)
writeLines(paste(c(con2, " STEP 9  |  Summary and what to check next", "TAXAPEAK_DONE"), collapse = "\n"), tmp, sep = "")
check("the end of a run is recognised", tp_parse_progress(tp_read_console(tmp))$done)
check("NCBI's waiting rules cannot be lowered by the app", TP_NCBI_MIN_SUBMIT_DELAY >= 10 && TP_NCBI_MIN_POLL >= 60 && S0$blast_submit_delay >= 10 && S0$blast_poll_interval >= 60)
check("times are written in words", tp_fmt_time(42) == "42 s" && tp_fmt_time(125) == "2 min 05 s" && tp_fmt_time(3700) == "1 h 01 min")

cat("\n== 6. What the numbers of a try mean ==\n")
one <- function(passed, spec, err) data.frame(Samples = 24, Passed = passed, Merged_FR = 5, Single_Read = passed - 5, Median_Length = 1100,
                                              Errors_per_kb = err, Species_Possible = spec)
check("Q10-style result (more passes, tripled errors) says STOP", tp_play_verdict(one(15, 3, 29.2), one(11, 7, 8.9))$tone == "bad")
check("more passes but fewer species is a warning", tp_play_verdict(one(13, 6, 9.2), one(11, 7, 8.9))$tone == "warn")
check("more species without more errors is fine", tp_play_verdict(one(14, 11, 8.5), one(11, 7, 8.9))$tone == "ok")
check("no change says leave it alone", grepl("leave it alone", tp_play_verdict(one(11, 7, 8.9), one(11, 7, 8.9))$text))
check("no sample passing is flagged", tp_play_verdict(one(0, 0, NA), one(11, 7, 8.9))$tone == "bad")
sw <- data.frame(Value = c(10, 15, 20, 25, 30), Passed = c(15, 14, 11, 11, 4), Species_Possible = c(3, 4, 7, 6, 3), Errors_per_kb = c(29.2, 14.5, 8.9, 7.8, 3.7))
check("the best value of a range is the peak of 'could reach species'", grepl("at 20 ", tp_sweep_verdict("trim_qv", sw), fixed = TRUE))
check("the range chart can be built", inherits(tp_sweep_plot("trim_qv", sw, 20), "ggplot"))

cat("\n== 7. What the app remembers ==\n")
check("config is written and read back", tp_config_write(list(input_dir = "D:/x")) && identical(tp_config_read()$input_dir, "D:/x"))
check("NCBI e-mail goes to .Renviron and replaces the old line", {
  tp_renviron_set(list(NCBI_EMAIL = "a@b.org", NCBI_API_KEY = ""))
  tp_renviron_set(list(NCBI_EMAIL = "c@d.org", NCBI_API_KEY = "k123"))
  r <- readLines(tp_renviron_file())
  sum(grepl("^NCBI_EMAIL=", r)) == 1 && any(r == 'NCBI_EMAIL="c@d.org"') && any(r == 'NCBI_API_KEY="k123"') && Sys.getenv("NCBI_EMAIL") == "c@d.org"
})
check("e-mail addresses are checked", tp_valid_email("name@uni.edu") && !tp_valid_email("name@uni") && !tp_valid_email(""))
check("the pages can be built", inherits(shinyApp(tp_ui(E), tp_server), "shiny.appobj"))
check("app code is plain ASCII (safe on every Windows)", {
  files <- c(list.files(file.path(app, "code"), full.names = TRUE), file.path(app, "app.R"), file.path(app, "engine", "run_pipeline.R"),
             list.files(file.path(ROOT, "setup"), pattern = "\\.(R|ps1)$", full.names = TRUE), list.files(ROOT, pattern = "\\.bat$", full.names = TRUE))
  all(vapply(files, function(f) { b <- readBin(f, "raw", file.size(f)); !any(b > as.raw(127)) }, TRUE))
})


cat("\n== 8. Trees (made-up sequences with a known answer) ==\n")
if (length(tp_tree_missing())) {
  cat("  (ape / phangorn / DECIPHER not installed - the tree checks are skipped)\n")
} else {
  set.seed(7)
  mut <- function(s, p) { x <- strsplit(s, "")[[1]]; i <- which(runif(length(x)) < p); x[i] <- sample(c("A", "C", "G", "T"), length(i), TRUE); paste(x, collapse = "") }
  anc <- paste(sample(c("A", "C", "G", "T"), 1400, TRUE), collapse = "")
  cA <- mut(anc, 0.06); cB <- mut(anc, 0.06)
  sq <- c(A1 = mut(cA, .01), A2 = mut(cA, .01), A3 = substr(mut(cA, .01), 1, 900), B1 = mut(cB, .01), B2 = substr(mut(cB, .01), 400, 1400),
          B3 = mut(cB, .01), refA = E$revcomp(mut(cA, .005)))
  rows <- data.frame(Key = names(sq), Label = names(sq), Kind = c(rep("sample", 6), "ref"), Group = c("g1", "g1", "g2", "g1", "g2", "g2", "Type strain / reference"),
                     Genus = "x", Sequence = unname(sq), stringsAsFactors = FALSE)
  trees <- list()
  for (m in c("nj", "upgma", "ml")) {
    o <- tp_tree_run(rows, method = m, model = "K80", boot = if (m == "nj") 100 else 0, min_shared = 300, revcomp = E$revcomp)
    trees[[m]] <- o
    u <- ape::unroot(o$tree)
    check(sprintf("%-5s finds the two families that were put in", m),
          ape::is.monophyletic(u, c("A1", "A2", "A3", "refA")) || ape::is.monophyletic(u, c("B1", "B2", "B3")))
  }
  o <- trees$nj
  check("a reference that reads the other way round is turned first", o$identity["refA", "A1"] > 97)
  check("identity table: 100 on the diagonal, the same in both directions", all(diag(o$identity) == 100) && isTRUE(all.equal(o$identity, t(o$identity))))
  two <- rbind(a = strsplit(strrep("ACGT", 250), "")[[1]], b = strsplit(strrep("ACGT", 250), "")[[1]]); two["b", 1:10] <- "N"; two["b", 11:20] <- c("C", "G", "T", "A")[rep(1:4, 3)[1:10]]
  check("identity counts only clear bases (10 differences in 990 compared = 98.99 %)", abs(tp_identity(two)["a", "b"] - 100 * 980 / 990) < 1e-9)
  bs <- suppressWarnings(as.numeric(o$tree$node.label))
  check("bootstrap gives a percentage for the branches", o$boot == 100 && sum(!is.na(bs)) >= 3 && all(bs[!is.na(bs)] >= 0 & bs[!is.na(bs)] <= 100))
  check("the strong families get strong bootstrap support", max(bs, na.rm = TRUE) >= 95)
  r_mid <- tp_root_tree(o$tree, "midpoint"); r_out <- tp_root_tree(o$tree, "B3"); r_no <- tp_root_tree(o$tree, "none")
  check("rooting: midpoint and outgroup give a rooted tree, 'not rooted' leaves it alone",
        ape::is.rooted(r_mid) && ape::is.rooted(r_out) && identical(r_no, o$tree) && setequal(r_mid$tip.label, o$tree$tip.label))
  o2 <- tp_tree_run(rbind(rows, data.frame(Key = "short", Label = "short", Kind = "sample", Group = "g1", Genus = "x", Sequence = substr(sq[["B1"]], 1150, 1400))),
                    min_shared = 300, revcomp = E$revcomp)
  check("a sequence that shares too little with others is left out and named", identical(o2$dropped, "short") && !"short" %in% o2$tree$tip.label && o2$min_shared_seen >= 300)
  rnd <- function() paste(sample(c("A", "C", "G", "T"), 900, TRUE), collapse = "")
  o3 <- tp_tree_run(data.frame(Key = 1:3, Label = c("r1", "r2", "r3"), Kind = "sample", Group = "All", Genus = "x", Sequence = c(rnd(), rnd(), rnd()), stringsAsFactors = FALSE),
                    "nj", "raw", min_shared = 100)
  check("unrelated sequences are flagged (least similar pair below 75 %)", o3$lowest$value < 75 && o$lowest$value > 85)
  gap <- rbind(x = c(rep("A", 50), rep("-", 50)), y = c(rep("-", 50), rep("C", 50)), z = rep(c("A", "C"), each = 50))
  e <- tryCatch(tp_build_tree(gap, "nj", "K80"), error = function(e) conditionMessage(e))
  check("two sequences with no shared bases give a plain message, not a broken tree", is.character(e) && grepl("cannot be calculated", e))
  check("fewer than 3 sequences and too many sequences are refused", inherits(try(tp_tree_run(rows[1:2, ]), silent = TRUE), "try-error") &&
          inherits(try(tp_tree_run(rows[rep(1, TP_TREE_MAX + 1), ]), silent = TRUE), "try-error"))
  fa <- tp_parse_fasta(">NR_115714.1 Bacillus cereus strain ATCC 14579 16S ribosomal RNA, complete sequence\nACGU\nNNxx\n>X2 thing\nAC-GT\n")
  check("FASTA text is read (U becomes T, odd letters become N)", nrow(fa) == 2 && fa$Sequence[1] == "ACGTNNNN" && fa$Sequence[2] == "ACGT")
  check("reference names are tidied", tp_ref_name(fa$Header[1]) == "Bacillus cereus ATCC 14579")
  check("accession numbers are read from free text", identical(tp_parse_accessions(" NR_1.1, NR_2.1;NR_3  bad|one "), c("NR_1.1", "NR_2.1", "NR_3")))
  cache <- tempfile("pb_cache_"); n_calls <- 0
  fake <- function(batch) { n_calls <<- n_calls + 1; paste(sprintf(">%s Mockbacter exemplum strain M1 16S ribosomal RNA, partial sequence\n%s", batch[batch != "NR_GONE.1"], sq[["A1"]]), collapse = "\n") }
  fe <- tp_fetch_fasta(E, c("NR_1.1", "NR_2.1", "NR_GONE.1"), list(), cache, fetch = fake)
  check("reference sequences are fetched, and a missing one is reported", nrow(fe) == 2 && identical(attr(fe, "missing"), "NR_GONE.1") && all(nchar(fe$Sequence) == 1400))
  fe2 <- tp_fetch_fasta(E, c("NR_1.1", "NR_2.1"), list(), cache, fetch = fake)
  check("fetched sequences are kept: a second tree asks NCBI for nothing", n_calls == 1 && nrow(fe2) == 2)
  rf <- tp_tree_refs(fe)
  check("references become rows with their accession in the label", all(rf$Kind == "ref") && all(grepl("\\| NR_[12]\\.1$", rf$Label)))
  fres <- list(hits = data.frame(Sample_Key = c("S1", "S1", "S2", "S2", "S3"), Hit_Rank = c(1, 2, 1, 2, 1), Accession = c("NR_A.1", "NR_B.1", "NR_A.1", "NR_C.1", "MN_U.1"),
                                 Description = c("a", "b", "a", "c", "uncultured bacterium clone 7"), Scientific_Name = c("Aa aa", "Bb bb", "Aa aa", "Cc cc", "uncultured bacterium"), stringsAsFactors = FALSE))
  check("the best match of each sample is picked once; nameless 'uncultured' hits are not used",
        identical(tp_tree_ref_accessions(fres, c("S1", "S2", "S3"), 1)$Accession, "NR_A.1") && setequal(tp_tree_ref_accessions(fres, c("S1", "S2", "S3"), 2)$Accession, c("NR_A.1", "NR_B.1", "NR_C.1")))
  check("all four views can be drawn", {
    png <- tempfile(fileext = ".png"); grDevices::png(png, 900, 700)
    for (v in unname(TP_TREE_VIEWS)) tp_plot_tree(r_mid, o$tips, v)
    grDevices::dev.off(); file.size(png) > 5000
  })
  check("the charts can be built", inherits(tp_plot_identity(o$identity, tp_tip_order(r_mid)), "ggplot") && inherits(tp_plot_alignment(o$aln), "ggplot") &&
          inherits(tp_plot_conservation(o$aln), "ggplot") && setequal(tp_tip_order(r_mid), o$tree$tip.label))
  out <- tempfile("pb_tree_"); dir.create(out)
  tf <- tp_tree_write(o, out, "Sanger")
  check("tree files are written (Newick, aligned FASTA, identity table, PDF, methods, names and groups)", length(tf) == 6 && all(file.exists(tf)) && all(file.size(tf) > 100))
  check("the Newick file reads back as the same tree", {
    back <- ape::read.tree(tf[["newick"]])
    setequal(back$tip.label, o$tree$tip.label) && ape::dist.topo(ape::unroot(back), ape::unroot(o$tree)) == 0
  })
  check("the methods text names the tools that were used", any(grepl("DECIPHER", readLines(tf[["methods"]]))) && any(grepl("neighbor-joining", readLines(tf[["methods"]]))) &&
          any(grepl("100 bootstrap", readLines(tf[["methods"]]))))
  check("the tree files show up in the list of result files", any(grepl("_Tree.pdf$", tp_output_files(out, "Sanger")$File)) && all(nzchar(tp_output_files(out, "Sanger")$What)))

  cat("\n== 8b. Your names, colours and groups; pictures to keep ==\n")
  tips <- o$tips; tips$ID <- c("1", "2", "3", "4", "5", "6", "NR_9.1")[match(tips$Key, rows$Key)]
  tips$Name <- c(rep("Bacillus cereus", 3), rep("Micrococcus luteus", 3), "Bacillus cereus ATCC 14579")[match(tips$Key, rows$Key)]
  o$tips <- tips
  st0 <- tp_tree_style_default(tips, "type strains")
  check("the start: a group per folder of samples, the type strains apart, a group 'no group', the names as built",
        identical(st0$groups$Key, c("g1", "g2", "ref", "none")) && identical(unname(st0$group[tips$Label[tips$Kind == "ref"]]), "ref") &&
          identical(unname(st0$name), tips$Label) && isTRUE(st0$opts$colour_names) && !isTRUE(st0$opts$colour_branches))
  check("names for all sequences at once: sample + name, sample only, name + sample", {
    a <- tp_style_pattern_names(tips, "id_name"); b <- tp_style_pattern_names(tips, "id"); cc <- tp_style_pattern_names(tips, "name_id")
    r <- tips$Kind == "ref"; i <- which(tips$Key == "A1")
    a[i] == "1 Bacillus cereus" && b[i] == "1" && cc[i] == "Bacillus cereus 1" && a[r] == "Bacillus cereus ATCC 14579 (NR_9.1)" && b[r] == "Bacillus cereus ATCC 14579"
  })
  st <- st0
  st$name[tips$Label] <- tp_style_pattern_names(tips, "id_name")
  st$name[[tips$Label[1]]] <- "  My  <b>isolate</b>\n\tline two  "
  st$groups <- rbind(st$groups[st$groups$Key != "none", ], data.frame(Key = "u1", Name = "Soil isolates", Colour = "#e63946", stringsAsFactors = FALSE),
                     data.frame(Key = "BAD KEY", Name = "x", Colour = "red", stringsAsFactors = FALSE), st$groups[st$groups$Key == "none", ])
  st$group[tips$Label[tips$Key %in% c("A1", "B1")]] <- "u1"
  st$group[tips$Label[tips$Key == "B2"]] <- "nonexistent"
  st$opts$colour_branches <- "TRUE"; st$opts$dots <- TRUE; st$opts$legend <- "maybe"
  sf <- tp_tree_style_fit(st, tips, "type strains")
  check("a style is checked: names made one line, colours #RRGGBB, unknown groups and keys refused, 'no group' last",
        identical(sf$name[[tips$Label[1]]], "My <b>isolate</b> line two") && "u1" %in% sf$groups$Key && !"BAD KEY" %in% sf$groups$Key &&
          identical(sf$groups$Colour[sf$groups$Key == "u1"], "#E63946") && identical(utils::tail(sf$groups$Key, 1), "none") &&
          identical(unname(sf$group[tips$Label[tips$Key == "B2"]]), st0$group[[tips$Label[tips$Key == "B2"]]]) &&
          isTRUE(sf$opts$colour_branches) && isTRUE(sf$opts$legend))
  check("the editor shows names as text, never as page code", {
    h <- as.character(tp_tree_style_box(tips, sf, tp_tip_order(r_mid)))
    !grepl("<b>isolate", h, fixed = TRUE) && grepl("&lt;b&gt;isolate", h, fixed = TRUE) && length(gregexpr("data-style-name=", h)[[1]]) == nrow(tips) &&
      grepl('data-style-gdel="u1"', h, fixed = TRUE) && !grepl('data-style-gdel="g1"', h, fixed = TRUE)
  })
  check("only the groups in use are in the legend; branches of one group take its colour", {
    k <- tp_tree_style_for(sf, r_mid$tip.label)$key
    lg <- tp_style_legend(sf, k)
    ec <- tp_edge_colours(r_mid, k, stats::setNames(sf$groups$Colour, sf$groups$Key))
    tip_edge <- match(match("u1", k), r_mid$edge[, 2])
    setequal(lg$Key, unique(k[k != "none"])) && length(ec) == nrow(r_mid$edge) && ec[tip_edge] == "#E63946"
  })
  pic <- tempfile("tp_pic_"); dir.create(pic)
  magic <- function(f, n) readBin(f, "raw", n)
  check("the tree can be drawn in every view with names, colours, dots and the legend", {
    png <- tempfile(fileext = ".png"); grDevices::png(png, 1000, 800)
    for (v in unname(TP_TREE_VIEWS)) tp_plot_tree(r_mid, tips, v, style = sf)
    grDevices::dev.off(); file.size(png) > 5000
  })
  check("pictures: SVG, PDF, PNG and TIFF are written and are what their name says", {
    ok <- vapply(c("svg", "pdf", "png", "tiff"), function(fmt) {
      f <- file.path(pic, tp_picture_name("Sanger", "nj", "tree", "phylogram", fmt, 350))
      tp_tree_picture(o, f, "tree", fmt, 17.4, NA, 350, "white", 8, "phylogram", "midpoint", TRUE, sf)
      m <- magic(f, 8)
      switch(fmt, svg = any(grepl("<svg", readLines(f, 3, warn = FALSE))), pdf = identical(rawToChar(m[1:4]), "%PDF"),
             png = identical(m[1:4], as.raw(c(0x89, 0x50, 0x4E, 0x47))), tiff = identical(m[1:4], as.raw(c(0x49, 0x49, 0x2A, 0x00))) || identical(m[1:4], as.raw(c(0x4D, 0x4D, 0x00, 0x2A))))
    }, TRUE)
    all(ok) && !any(grepl("<script", readLines(file.path(pic, "Sanger_TreePicture_NJ_phylogram.svg"), warn = FALSE), ignore.case = TRUE))
  })
  check("a PNG at 350 dpi has 350 dpi and exactly the pixels the page shows", {
    f <- file.path(pic, "Sanger_TreePicture_NJ_phylogram_350dpi.png")
    r <- tp_tree_picture(o, f, "tree", "png", 17.4, NA, 350, "white", 8, "phylogram", "midpoint", TRUE, sf)
    b <- readBin(f, "raw", 4096)
    w <- sum(as.numeric(b[17:20]) * 256^(3:0)); h <- sum(as.numeric(b[21:24]) * 256^(3:0)); i <- grepRaw("pHYs", b)
    ppm <- sum(as.numeric(b[(i + 4):(i + 7)]) * 256^(3:0))
    w == round(17.4 / 2.54 * 350) && isTRUE(all(c(w, h) == r$px)) && abs(ppm * 0.0254 - 350) < 1
  })
  check("the charts can be saved as pictures too, and a picture too big for memory is refused", {
    ok <- vapply(c("identity", "alignment", "conservation"), function(w) {
      f <- file.path(pic, tp_picture_name("Sanger", "nj", w, "phylogram", "png", 300))
      tp_tree_picture(o, f, w, "png", 17.4, NA, 300, "white", 8, "phylogram", "midpoint", TRUE, sf); file.size(f) > 5000
    }, TRUE)
    all(ok) && !tp_picture_check("tiff", 120, 120, 1200)$ok && tp_picture_check("svg", 120, 120, 1200)$ok && !tp_picture_check("png", 2, 10, 300)$ok &&
      inherits(try(tp_tree_picture(o, file.path(pic, "x.png"), "tree", "png", 120, 120, 1200), silent = TRUE), "try-error")
  })
  check("the height fits the tree: more sequences or bigger letters give a taller picture",
        tp_picture_height("tree", 40, "phylogram", 8) > tp_picture_height("tree", 10, "phylogram", 8) &&
          tp_picture_height("tree", 20, "phylogram", 12) > tp_picture_height("tree", 20, "phylogram", 8) &&
          tp_picture_height("tree", 20, "fan", 8, 17.4) >= 17.4)
  out2 <- tempfile("tp_tree2_"); dir.create(out2)
  tf2 <- tp_tree_write(o, out2, "Sanger", sf)
  check("the tree files use your names; the names, groups and colours are listed", {
    nw <- ape::read.tree(tf2[["newick"]])
    shown <- unname(sf$name[tips$Label]); plain <- shown[grepl("^[A-Za-z0-9 .]+$", shown)]
    length(plain) >= 3 && all(gsub(" ", "_", plain) %in% nw$tip.label) && !any(tips$Label %in% nw$tip.label)
  } && {
    csv <- utils::read.csv(tf2[["names"]], stringsAsFactors = FALSE)
    nrow(csv) == nrow(tips) && "Soil isolates" %in% csv$Group && all(grepl("^#[0-9A-F]{6}$", csv$Colour)) &&
      setequal(csv$Name_in_Newick_and_FASTA, ape::read.tree(tf2[["newick"]])$tip.label)
  })
  check("in the Newick and FASTA files a name has no Newick signs, is never there twice, and is the same in both files", {
    x <- tp_file_labels(c("Isolate 7 (soil)", "A B", "A_B", "Strain [A]: 1, b;c", ""))
    st3 <- sf; st3$name[tips$Label[1:3]] <- c("A B", "A_B", "Strain [A]: 1, b;c")
    out3 <- tempfile("tp_tree3_"); dir.create(out3); tf3 <- tp_tree_write(o, out3, "Sanger", st3)
    nw <- ape::read.tree(tf3[["newick"]]); fa <- sub("^>", "", grep("^>", readLines(tf3[["fasta"]]), value = TRUE))
    !anyDuplicated(x) && !any(grepl("[][(),:;' ]", x)) && all(nzchar(x)) &&
      length(nw$tip.label) == nrow(tips) && !anyDuplicated(nw$tip.label) && setequal(nw$tip.label, fa) && all(c("A_B", "A_B_1") %in% nw$tip.label)
  })
  check("your names, groups and colours are kept in the results folder and read back the same", {
    tp_tree_style_write(sf, out2)
    back <- tp_tree_style_fit(tp_tree_style_read(out2), tips, "type strains")
    identical(back, sf)
  })
  check("a damaged or hostile style file is not trusted", {
    writeLines('{"tips": {"Label": ["x"], "Name": ["y"], "Group": ["z"]}, "groups": [{"Key": "../../x", "Name": "<script>", "Colour": "javascript:1"}], "opts": {"legend": "rm -rf"}}',
               file.path(out2, TP_STYLE_FILE))
    bad <- tp_tree_style_fit(tp_tree_style_read(out2), tips, "type strains")
    writeLines("not json at all", file.path(out2, TP_STYLE_FILE))
    identical(bad$groups, st0$groups) && identical(bad$name, st0$name) && isTRUE(bad$opts$legend) && is.null(tp_tree_style_read(out2))
  })
  check("a saved picture is listed with the results; an SVG is never opened from the page (it could carry a script)", {
    file.copy(list.files(pic, full.names = TRUE), out2)
    lf <- tp_output_files(out2, "Sanger")$File
    any(grepl("_TreePicture_.*\\.tif$", lf)) && any(grepl("_TreePicture_.*\\.png$", lf)) && !any(grepl("\\.svg$", lf)) &&
      tp_can_open(file.path(out2, "Sanger_TreePicture_NJ_phylogram_350dpi.tif"), out2) && !tp_can_open(file.path(out2, "Sanger_TreePicture_NJ_phylogram.svg"), out2)
  })
}


cat("\n== 10. The guards, attacked ==\n")
check("the server is addressed as this computer only (DNS-rebinding names are refused)",
      tp_host_is_local("127.0.0.1:4321") && tp_host_is_local("localhost:4321") && !tp_host_is_local("evil.example:4321") &&
        !tp_host_is_local("127.0.0.1.evil.example") && !tp_host_is_local("") && !tp_host_is_local(c("127.0.0.1", "x")))
check("a live connection must come from the app's own page (other sites and other local ports are refused)",
      tp_origin_is_own("http://127.0.0.1:4321", "127.0.0.1:4321") && !tp_origin_is_own("http://evil.example", "127.0.0.1:4321") &&
        !tp_origin_is_own("http://127.0.0.1:9999", "127.0.0.1:4321") && !tp_origin_is_own("null", "127.0.0.1:4321") &&
        !tp_origin_is_own("https://127.0.0.1:4321", "127.0.0.1:4321"))
old_opt <- options(taxapeak.token = "s3cretOfThisStart")
check("the start secret is needed, and a wrong or missing one is refused",
      tp_token_ok("?token=s3cretOfThisStart") && tp_token_ok("token=s3cretOfThisStart&x=1") && !tp_token_ok("?token=s3cretOfThisStar") &&
        !tp_token_ok("") && !tp_token_ok(NULL) && !tp_token_ok("?token=") && !tp_token_ok("?token[]=s3cretOfThisStart"))
check("a page request needs the right address and the secret together",
      tp_request_allowed(list(HTTP_HOST = "127.0.0.1:4321", QUERY_STRING = "?token=s3cretOfThisStart")) &&
        !tp_request_allowed(list(HTTP_HOST = "evil.example", QUERY_STRING = "?token=s3cretOfThisStart")) &&
        !tp_request_allowed(list(HTTP_HOST = "127.0.0.1:4321", QUERY_STRING = "")))
options(old_opt)
check("without the launcher (started by hand from R) no secret is in use", tp_token_ok(""))
check("e-mail and key: only plain forms are accepted", tp_valid_email("first.last+lab@uni-x.ac.in") && !tp_valid_email("a@b") && !tp_valid_email("a b@c.org") &&
        !tp_valid_email("a@b.org\nR_PROFILE_USER=x") && tp_valid_key("0123456789abcdef0123456789abcdef0123") && !tp_valid_key("abc def") &&
        !tp_valid_key("abc\nEVIL=1") && !tp_valid_key("short") && !tp_valid_key("key\"; rm -rf") && !tp_valid_key(""))
check("a crafted value cannot add a line of its own to .Renviron (the file is left untouched)", {
  before <- readLines(tp_renviron_file())
  r1 <- tp_renviron_set(list(NCBI_API_KEY = "abc\nR_PROFILE_USER=C:/evil.R"))
  r2 <- tp_renviron_set(list(NCBI_EMAIL = "a@b.org\"\nEVIL=\"1"))
  r3 <- tp_renviron_set(list(`EVIL\nX` = "1"))
  !r1 && !r2 && !r3 && identical(readLines(tp_renviron_file()), before) && !any(grepl("EVIL|R_PROFILE_USER", readLines(tp_renviron_file())))
})
root <- tempfile("tp_open_"); dir.create(file.path(root, "sub"), recursive = TRUE)
for (f in c("Sanger_Results.xlsx", "Sanger_Tree.pdf", "Sanger_evil.bat", "Sanger_evil.exe", "Sanger_evil.ps1", "Sanger_evil.vbs", "Sanger_evil.js", "Sanger_evil.R",
            "Sanger_evil.lnk", "Sanger_evil.hta", "Sanger_report.pdf.bat", "Sanger_noext", "sub/Sanger_Results.xlsx")) writeLines("x", file.path(root, f))
outside <- tempfile(fileext = ".pdf"); writeLines("x", outside)
check("Open: documents of the results folder open, the folder itself opens",
      tp_can_open(file.path(root, "Sanger_Results.xlsx"), root) && tp_can_open(file.path(root, "Sanger_Tree.pdf"), root) && tp_can_open(root, root))
check("Open: programs and scripts are refused, even inside the results folder and even with a double ending",
      !any(vapply(c("Sanger_evil.bat", "Sanger_evil.exe", "Sanger_evil.ps1", "Sanger_evil.vbs", "Sanger_evil.js", "Sanger_evil.R", "Sanger_evil.lnk",
                    "Sanger_evil.hta", "Sanger_report.pdf.bat", "Sanger_noext"), function(f) tp_can_open(file.path(root, f), root), TRUE)))
check("Open: nothing outside the results folder, no '..', no other folder, no made-up path",
      !tp_can_open(outside, root) && !tp_can_open(file.path(root, "..", basename(outside)), root) && !tp_can_open(file.path(root, "sub"), root) &&
        !tp_can_open(file.path(root, "nothing.pdf"), root) && !tp_can_open(file.path(root, "Sanger_Results.xlsx"), "") &&
        !tp_can_open(NULL, root) && !tp_can_open(c("a", "b"), root) && !tp_can_open(paste0(root, "x/../", basename(root), "/../", basename(outside)), root))
link <- file.path(root, "Sanger_link.pdf")
if (isTRUE(suppressWarnings(file.symlink(outside, link))))
  check("Open: a link that points out of the results folder is refused", !tp_can_open(link, root))
of <- tp_output_files(root, "Sanger")
check("the list of result files shows documents only", setequal(of$File, c("Sanger_Results.xlsx", "Sanger_Tree.pdf")))
evil <- "<img src=x onerror=alert(1)>\"><script>alert(2)</script>"
bad <- list(identification = data.frame(Sample_Key = evil, Group = evil, Sample_ID = evil, Assigned_Name = evil, Assigned_Rank = evil, Confidence = evil,
                                        Best_Identity = evil, Query_Cover = evil, Sequence_Length = evil, Note = evil, stringsAsFactors = FALSE),
            pairs = data.frame(Sample_Key = evil, Group = evil, Sample_ID = evil, Reads = evil, Pass = TRUE, Method = evil, Length = evil, Overlap_bp = evil,
                               Bases_Corrected = evil, Pct_Ambiguous = evil, Errors_per_kb = evil, Fail_Reason = evil, Note = evil, stringsAsFactors = FALSE))
html <- paste(c(unlist(tp_names_table(bad)), unlist(tp_qc_table(bad)),
                unlist(tp_scan_table(data.frame(File = evil, Group = evil, Run = evil, Sample_ID = evil, Direction = "F", Status = evil, stringsAsFactors = FALSE)))), collapse = " ")
check("hostile text in names, notes, numbers or status is shown as text, never as page code",
      !grepl("<img|<script|<svg|<iframe", html) && grepl("&lt;img", html, fixed = TRUE) &&
        all(grepl("^[A-Za-z0-9_ -]*$", regmatches(html, gregexpr('(?<=class=")[^"]*', html, perl = TRUE))[[1]])))
check("a number that is not a number is not shown at all", identical(tp_int(c("12", evil, NA)), c("12", "-", "-")) && tp_num(evil) == "-")
dirty <- list(pairs = data.frame(Sample_Key = "S1", Sample_ID = "1", Group = "g", Pass = "TRUE", Sequence = "AC<script>GT", stringsAsFactors = FALSE),
              settings = list(ncbi_api_key = "LEAKEDKEY", ncbi_email = "leak@x.org", trim_qv = "25", min_overlap = "not a number", output_prefix = "Sanger",
                              run_blast = "yes", surprise = function() stop("ran!"), id_species = list(99), blast_where = "<img src=x onerror=alert(1)>",
                              type_strains_only = "yes"), extra = function() stop("ran!"))
cl <- tp_clean_results(dirty, E)
check("results from disk: secrets removed, numbers forced to numbers, unknown things dropped",
      identical(cl$settings$ncbi_api_key, "") && identical(cl$settings$ncbi_email, "") && cl$settings$trim_qv == 25 &&
        cl$settings$min_overlap == S0$min_overlap && cl$settings$id_species == S0$id_species && is.null(cl$settings$surprise) && is.null(cl$extra) &&
        isTRUE(cl$pairs$Pass) && cl$pairs$Sequence == "ACscriptGT" &&
        setequal(setdiff(names(cl$settings), c("ncbi_api_key", "ncbi_email", "blast_where", "type_strains_only")), names(S0)) &&
        identical(cl$settings$blast_where, "NCBI") && isTRUE(cl$settings$type_strains_only) &&
        identical(tp_clean_results(c(dirty[1], list(settings = list(blast_where = "this computer (BLAST+ 2.17.0)", blast_database = "nt"))), E)$settings$blast_where,
                  "this computer (BLAST+ 2.17.0)"))
check("results from disk: something that is not a result is refused", is.null(tp_clean_results(list(pairs = "x"), E)) && is.null(tp_clean_results("x", E)) &&
        is.null(tp_clean_results(list(pairs = data.frame(a = 1)), E)))
check("saved R objects from a folder are read only where that is safe (R 4.4 or newer)", identical(tp_rds_is_safe_here(), getRversion() >= "4.4.0"))
check("the test switches accept an address on this computer only",
      tp_local_test_url("http://127.0.0.1:8791/Blast.cgi") && tp_local_test_url("http://localhost:1/") && !tp_local_test_url("http://evil.example/Blast.cgi") &&
        !tp_local_test_url("https://blast.ncbi.nlm.nih.gov/Blast.cgi") && !tp_local_test_url("http://127.0.0.1.evil.example/Blast.cgi") &&
        !tp_local_test_url("http://127.0.0.1@evil.example/") && !tp_local_test_url(""))
check("values from the page are forced into their range and their list",
      tp_clamp("9999", 10, 30, 20) == 30 && tp_clamp(-5, 10, 30, 20) == 10 && tp_clamp("x; system('calc')", 10, 30, 20) == 20 && tp_clamp(NULL, 10, 30, 20) == 20 &&
        tp_clamp(c(1, 2), 10, 30, 20) == 20 && tp_pick("nt", c("16S", "nt"), "16S") == "nt" && tp_pick("my_db; x", c("16S", "nt"), "16S") == "16S" && tp_pick(NULL, "a", "a") == "a")
check("the page may load code and data from the app itself only (no outside address in the policy)",
      !grepl("https?://(?!127\\.0\\.0\\.1|localhost)", TP_CSP, perl = TRUE) && grepl("object-src 'none'", TP_CSP, fixed = TRUE) && grepl("default-src 'self'", TP_CSP, fixed = TRUE))
code_files <- c(list.files(file.path(app, "code"), full.names = TRUE), file.path(app, "app.R"), list.files(file.path(app, "engine"), full.names = TRUE),
                list.files(file.path(app, "www"), pattern = "\\.(js|css|svg)$", full.names = TRUE), list.files(file.path(ROOT, "setup"), full.names = TRUE),
                list.files(ROOT, pattern = "\\.bat$", full.names = TRUE))
urls <- unique(unlist(lapply(code_files, function(f) { t <- paste(readLines(f, warn = FALSE), collapse = "\n"); regmatches(t, gregexpr("(https?|ftp|wss?)://[A-Za-z0-9.-]+", t))[[1]] })))
hosts <- unique(sub("\\.$", "", sub("^\\w+://", "", urls)))
hosts <- setdiff(hosts, "127")                      # "127" is the start of 127.0.0.1 inside a pattern
check(sprintf("the program contacts only NCBI, CRAN and this computer (%d addresses in the code)", length(hosts)),
      length(hosts) >= 4 && all(grepl("(^|\\.)ncbi\\.nlm\\.nih\\.gov$|(^|\\.)r-project\\.org$|^127\\.0\\.0\\.1$|^localhost$|^www\\.w3\\.org$|\\.invalid$", hosts)))
  if (!all(grepl("ncbi\\.nlm\\.nih\\.gov$|r-project\\.org$|^127\\.0\\.0\\.1$|^localhost$|^www\\.w3\\.org$|\\.invalid$", hosts))) cat("        addresses:", paste(hosts, collapse = ", "), "\n")
check("no code is hidden: no encoded blocks, no invisible characters, no code built from text", {
  all(vapply(code_files, function(f) {
    b <- readBin(f, "raw", file.size(f)); t <- rawToChar(b[b <= as.raw(127)])
    !any(b > as.raw(127)) && !grepl("[A-Za-z0-9+/]{80,}={0,2}", t) && !grepl("eval\\s*\\(\\s*parse|Invoke-Expression|EncodedCommand|FromBase64String|atob\\(|String\\.fromCharCode", t)
  }, TRUE))
})
check("the setup changes nothing in Windows: no registry writes, no tasks, no services, no firewall or antivirus settings", {
  t <- paste(unlist(lapply(c(list.files(file.path(ROOT, "setup"), full.names = TRUE), list.files(ROOT, pattern = "\\.bat$", full.names = TRUE)), readLines, warn = FALSE)), collapse = "\n")
  !grepl("reg(\\.exe)? add|New-ItemProperty|Set-ItemProperty|schtasks|ScheduledTask|New-Service|netsh|Firewall|MpPreference|Set-ExecutionPolicy|RunOnce|setx |SetEnvironmentVariable|Remove-Item|\\bdel /|rmdir|format-volume", t, ignore.case = TRUE)
})
tmp_root <- tempfile("tp_integ_"); dir.create(file.path(tmp_root, "app"), recursive = TRUE)
writeLines("a <- 1", file.path(tmp_root, "app", "x.R")); writeLines("hello", file.path(tmp_root, "README.md"))
sha <- function(p) { con <- file(p, "rb"); on.exit(close(con)); paste(as.character(openssl::sha256(con)), collapse = "") }
writeLines(c(paste0(sha(file.path(tmp_root, "app", "x.R")), "  app/x.R"), paste0(sha(file.path(tmp_root, "README.md")), "  README.md")), file.path(tmp_root, "CHECKSUMS.sha256"))
i1 <- tp_integrity(tmp_root)
writeLines("a <- 1; system('calc')", file.path(tmp_root, "app", "x.R")); unlink(file.path(tmp_root, "README.md"))
i2 <- tp_integrity(tmp_root)
check("a changed or missing program file is noticed", isTRUE(i1$ok) && i1$n == 2 && identical(i2$ok, FALSE) && identical(i2$changed, "app/x.R") && identical(i2$missing, "README.md"))
man <- file.path(ROOT, "CHECKSUMS.sha256")
if (file.exists(man)) {
  ig <- tp_integrity(ROOT)
  check(sprintf("this copy of TaxaPeak matches its own checksum list (%d files)", ig$n), isTRUE(ig$ok))
  if (!isTRUE(ig$ok)) cat("        changed:", paste(c(ig$changed, ig$missing), collapse = ", "), "\n")
}

cat("\n== 10b. Your own choice of forward and reverse reads ==\n")
# a made-up folder: samples 1 and 2 with F and R, sample 3 forward twice (two injections), a read whose name
# was not understood, a negative control, a duplicate copy, and a sample in another run folder
mk <- function(rel, status, id, dir, run = "Run1", dup = NA) data.frame(
  File = basename(rel), Rel_Path = rel, Full_Path = file.path("/x", rel), Folder = dirname(rel), Group = "G", Run = run,
  Duplicate_Of = dup, Status = status, Sample_ID = id, Direction = dir, stringsAsFactors = FALSE)
fx <- rbind(mk("G/Run1/F1.ab1", "Used", "1", "F"), mk("G/Run1/R1.ab1", "Used", "1", "R"),
            mk("G/Run1/F2.ab1", "Used", "2", "F"), mk("G/Run1/R2.ab1", "Used", "2", "R"),
            mk("G/Run1/F3.ab1", "Used", "3", "F"), mk("G/Run1/F3_again.ab1", "Used", "3", "F"),
            mk("G/Run1/odd_name.ab1", "Skipped: name not recognised", NA, NA),
            mk("G/Run1/NIL_F.ab1", "Negative control", NA, NA), mk("G/Run1/F1 copy.ab1", "Skipped: duplicate copy", NA, NA, dup = "G/Run1/F1.ab1"),
            mk("G/Run2/F1.ab1", "Used", "1", "F", run = "Run2"), mk("G/Run2/R1.ab1", "Used", "1", "R", run = "Run2"))
fx$Pair_Key <- ifelse(fx$Status == "Used", paste(fx$Folder, fx$Sample_ID, sep = "||"), NA)
rw <- tp_choice_rows(fx)
check("one row per sample, as the file names pair them", nrow(rw) == 4 && identical(rw$Sample_ID, c("1", "2", "3", "1")))
cd <- tp_choice_candidates(fx, rw[1, ])
check("a sample is offered the reads of its own run folder only, never a control or a duplicate copy",
      setequal(fx$Rel_Path[cd], c("G/Run1/F1.ab1", "G/Run1/R1.ab1", "G/Run1/F2.ab1", "G/Run1/R2.ab1", "G/Run1/F3.ab1", "G/Run1/F3_again.ab1", "G/Run1/odd_name.ab1")) &&
        identical(fx$Rel_Path[cd[1:2]], c("G/Run1/F1.ab1", "G/Run1/R1.ab1")))
check("nothing changed means the plain script's run", tp_choice_is_default(list()) && tp_choice_is_default(list(a = list(F = "auto", R = "auto", use = TRUE))))
k <- rw$Key
ch <- list(); ch[[k[1]]] <- list(F = "G/Run1/R1.ab1", R = "G/Run1/F1.ab1", use = TRUE)      # swapped
ch[[k[2]]] <- list(F = "G/Run1/odd_name.ab1", R = "none", use = TRUE)                       # a read whose name was not understood, no reverse
ch[[k[3]]] <- list(F = "G/Run1/F3_again.ab1", R = "auto", use = TRUE)                       # the second injection
ch[[k[4]]] <- list(F = "auto", R = "auto", use = FALSE)                                      # left out
rs <- tp_choice_resolve(fx, ch)
a <- rs$assign
check("your choice decides which read is the forward and which the reverse of each sample", {
  g <- function(key, d) a$Rel_Path[a$Key == key & a$Direction == d]
  identical(g(k[1], "F"), "G/Run1/R1.ab1") && identical(g(k[1], "R"), "G/Run1/F1.ab1") && identical(g(k[2], "F"), "G/Run1/odd_name.ab1") &&
    !length(g(k[2], "R")) && identical(g(k[3], "F"), "G/Run1/F3_again.ab1") && !k[4] %in% a$Key && identical(rs$left_out, k[4]) && !length(rs$problems)
})
fu <- tp_choice_apply(fx, rs)
check("the tiles and 'Try your numbers' see the same choice",
      fu$Status[fx$Rel_Path == "G/Run1/F3.ab1"] == "Not chosen" && fu$Status[fx$Rel_Path == "G/Run1/odd_name.ab1"] == "Used" &&
        all(fu$Status[fx$Run == "Run2"] == "Left out by you") && tp_scan_summary(fu)$samples == 3 && tp_scan_summary(fu)$paired == 1 && tp_scan_summary(fu)$f_only == 2)
ch2 <- ch; ch2[[k[2]]]$F <- "G/Run1/R1.ab1"
check("a read chosen for two samples is refused with a clear reason", any(grepl("chosen more than once", tp_choice_resolve(fx, ch2)$problems)))
ch3 <- ch; ch3[[k[2]]]$F <- "G/Run1/NIL_F.ab1"
check("a negative control or a read that is not offered cannot be chosen", any(grepl("can no longer be used", tp_choice_resolve(fx, ch3)$problems)))
check("a read you give to another sample leaves the sample it came from",
      { ch4 <- list(); ch4[[k[2]]] <- list(F = "G/Run1/F1.ab1", R = "auto", use = TRUE); r4 <- tp_choice_resolve(fx, ch4)
        !any(r4$assign$Key == k[1] & r4$assign$Direction == "F") && any(r4$assign$Key == k[2] & r4$assign$Rel_Path == "G/Run1/F1.ab1") })
pp <- tp_choice_for_pipeline(fx[, c("File", "Rel_Path", "Full_Path", "Folder", "Group", "Run", "Duplicate_Of")], a,
                             list(control_pattern = E$SETTINGS$control_pattern, remove_duplicates = TRUE))
check("the pipeline is handed only your reads, plus the controls and duplicate copies it reports anyway",
      setequal(pp$Rel_Path, c(a$Rel_Path, "G/Run1/NIL_F.ab1", "G/Run1/F1 copy.ab1")))
check("the pipeline's own name reading gives back exactly your sample and direction", {
  m <- E$parse_names(tools::file_path_sans_ext(pp$File), stats::setNames(list(TP_CHOICE_RX), TP_CHOICE_PATTERN_NAME))
  ch_rows <- match(a$Rel_Path, pp$Rel_Path)
  identical(m$id[ch_rows], a$Sample_ID) && identical(m$dir[ch_rows], a$Direction) && all(is.na(m$id[-ch_rows]))
})
check("under every dropdown the whole name of the read it shows; every choice carries its whole name", {
  h <- as.character(tp_choice_table(fx, ch))
  grepl('data-choice-file="2F">odd_name.ab1<', h, fixed = TRUE) && grepl('data-choice-file="2R">no reverse read<', h, fixed = TRUE) &&
    grepl('data-choice-file="1F">R1.ab1<', h, fixed = TRUE) && grepl('data-file="F3_again.ab1"', h, fixed = TRUE) &&
    identical(tp_choice_auto_files(fx, rw[3, ], "F"), "the better of: F3.ab1 / F3_again.ab1") &&
    identical(tp_choice_rows_info(fx, list())$rows[[1]]$autoFileF, "F1.ab1")
})
check("the dropdowns are built, the reads you chose are selected, and file names are escaped", {
  fx2 <- fx; fx2$File[7] <- "<b>odd</b>.ab1"
  h <- as.character(tp_choice_table(fx2, ch))
  grepl('data-choice-row="2" data-choice-what="F" class="changed"', h, fixed = TRUE) && !grepl("<b>odd</b>", h, fixed = TRUE) &&
    grepl("&lt;b&gt;odd", h, fixed = TRUE) && length(gregexpr("<select", h)[[1]]) == 8
})
rec <- tp_choice_record(fx, rs)
check("the record for the results folder lists every read and every sample left out",
      nrow(rec) == nrow(a) + 1 && "left out by you" %in% rec$Chosen && sum(rec$Chosen == "by you") == 4)

own <- list(); own[["own||1"]] <- list(Key = "own||1", Sample_ID = "X9", Group = "G", Run = "Run1", Folder = "G/Run1")
cho <- list(); cho[["own||1"]] <- list(F = "G/Run1/odd_name.ab1", R = "G/Run1/R2.ab1", use = TRUE)
ro <- tp_choice_resolve(fx, cho, own)
check("a pair you make from ticked reads is a sample of its own, and its reads leave the sample they were in", {
  g <- function(key, d) ro$assign$Rel_Path[ro$assign$Key == key & ro$assign$Direction == d]
  identical(g("own||1", "F"), "G/Run1/odd_name.ab1") && identical(g("own||1", "R"), "G/Run1/R2.ab1") &&
    identical(g(k[2], "F"), "G/Run1/F2.ab1") && !length(g(k[2], "R")) && !length(ro$problems) &&
    "by you (pair you made)" %in% tp_choice_record(fx, ro, own)$Chosen
})
check("the pipeline reads your pair under the name you gave it", {
  po <- tp_choice_for_pipeline(fx[, c("File", "Rel_Path", "Full_Path", "Folder", "Group", "Run", "Duplicate_Of")], ro$assign,
                               list(control_pattern = E$SETTINGS$control_pattern, remove_duplicates = TRUE))
  m <- E$parse_names(tools::file_path_sans_ext(po$File[po$Rel_Path == "G/Run1/odd_name.ab1"]), stats::setNames(list(TP_CHOICE_RX), "x"))
  identical(m$id, "X9") && identical(m$dir, "F")
})
check("renaming a pair you made shows the whole names of its two reads", {
  h <- as.character(tp_choice_table(fx, cho, own = own))
  box <- regmatches(h, regexpr('data-rename-box="[0-9]+"[^>]*>.*?data-rename-input', h))
  length(box) == 1 && grepl("odd_name.ab1", box, fixed = TRUE) && grepl("R2.ab1", box, fixed = TRUE)
})
check("the name of a pair you make is checked: taken, a control, odd characters", {
  rw2 <- tp_choice_rows(fx, own); Sn <- list(control_pattern = E$SETTINGS$control_pattern, pair_within = "folder")
  nzchar(tp_pair_name_problem("2", "G/Run1", "G", rw2, Sn)) && nzchar(tp_pair_name_problem("x9", "G/Run1", "G", rw2, Sn)) &&
    nzchar(tp_pair_name_problem("NIL7", "G/Run1", "G", rw2, Sn)) && nzchar(tp_pair_name_problem("a b", "G/Run1", "G", rw2, Sn)) &&
    nzchar(tp_pair_name_problem("x__F__y", "G/Run1", "G", rw2, Sn)) && nzchar(tp_pair_name_problem("<b>", "G/Run1", "G", rw2, Sn)) &&
    !nzchar(tp_pair_name_problem("2", "G/Run2", "G", rw2, Sn)) && !nzchar(tp_pair_name_problem("S2b", "G/Run1", "G", rw2, Sn)) &&
    identical(tp_pair_clean_name(" 007 "), "7") && identical(tp_pair_suggest_name(fx, c(3L, 4L), rw2, Sn), "2b")
})
check("every read that may be ticked is listed once; controls and duplicate copies are not",
      setequal(fx$Rel_Path[tp_pair_free(fx)], fx$Rel_Path[fx$Status %in% c("Used", "Skipped: name not recognised")]))

cat("\n== 10c. Understanding pairs ==\n")
check("direction words: F/R, fwd/rev and primer names; 'F12' (forward read of sample 12) is no direction word",
      identical(tp_word_dir(c("27F", "1492R", "fwd", "REV", "F12", "F", "R2", "ITS4", "GoFw")), c("F", "R", "F", "R", NA, "F", "R", "R", NA)) &&
        identical(tp_word_dir("GoFw", c(GOFW = "F")), "F"))
pf <- data.frame(File = c("Bact_S12_27F_A01.ab1", "Bact_S12_1492R_B01.ab1", "x-70-fwd.ab1", "x-70-rev.ab1",
                          "Tube15.GoFw.ab1", "Tube15.GoRv.ab1", "Tube16.GoFw.ab1", "Tube16.GoRv.ab1", "lonely_27F.ab1"),
                 Folder = "G/Run1", Group = "G", stringsAsFactors = FALSE)
sg <- tp_pair_suggest(pf, seq_len(nrow(pf)))
sgp <- sg[!is.na(sg$F) & !is.na(sg$R), , drop = FALSE]
check("pairs are suggested when names differ only in the direction word (and a well position), also a glued one (GoFw)",
      nrow(sgp) == 4 && setequal(paste(sgp$F, sgp$R), c("1 2", "3 4", "5 6", "7 8")) && setequal(sgp$Name, c("Bact-S12", "x-70", "Tube15", "Tube16")))
check("a read without a partner is suggested as a sample of one read (never paired with a wrong one)",
      sum(is.na(sg$R)) == 1 && sg$F[is.na(sg$R)] == 9 && identical(sg$Name[is.na(sg$R)], "lonely") && grepl("no partner", sg$How[is.na(sg$R)]))
pl <- data.frame(File = c("Tube15.top.ab1", "Tube15.bot.ab1", "Tube16.top.ab1", "Tube16.bot.ab1", "Bact_S12_27F_A01.ab1", "Bact_S12_1492R_B01.ab1"),
                 Folder = "G/Run1", Group = "G", stringsAsFactors = FALSE)
lr <- tp_pair_learn("Tube15.top.ab1", "Tube15.bot.ab1", "15")
check("a pair you make teaches its direction words and the shape of the names", !is.null(lr) &&
        identical(lr$words, c(TOP = "F", BOT = "R")) && lr$structure$pos == 3 && lr$structure$n == 3)
sg2 <- tp_pair_suggest(pl, 3:6, lr$words, list(lr$structure), taken_names = "Bact-S12")
check("... and with that, the other reads named the same way are paired too, under names not taken yet",
      any(sg2$F == 3 & sg2$R == 4, na.rm = TRUE) && "Bact-S12-2" %in% sg2$Name && !any(is.na(sg2$F) | is.na(sg2$R)))
check("only the words are remembered on this computer, and only clean ones", {
  tp_pair_words_save(c(GOFW = "F", GORV = "R", "BAD WORD" = "F", X1 = "Q", `<script>` = "R"))
  w <- tp_pair_words_load()
  identical(w, c(GOFW = "F", GORV = "R")) && identical(names(jsonlite::read_json(tp_pair_words_file())), c("GOFW", "GORV"))
})
check("a suggested name never looks like a negative control and never takes a sample's name", {
  rw3 <- tp_choice_rows(fx); Sn <- list(control_pattern = E$SETTINGS$control_pattern, pair_within = "folder")
  identical(tp_pair_usable_name("NIL3", "G/Run1", "G", rw3, Sn), "S-NIL3") && identical(tp_pair_usable_name("2", "G/Run1", "G", rw3, Sn), "2-2") &&
    identical(tp_pair_usable_name("<b>x</b>", "G/Run1", "G", rw3, Sn), "bxb")
})

cat("\n== 10d. Traces on 'Your numbers' ==\n")
tk <- tp_trace_samples(fx)
check("one entry per sample; folders named when there are several; single-direction samples marked",
      length(tk) == 4 && all(grepl("(G/Run", names(tk), fixed = TRUE)) && sum(grepl("forward read only", names(tk))) == 1)
check("long folder names are shortened for the list",
      identical(tp_trace_short_folder("Swab 20 degree/Swab 12 to 59_Run 2025-11-03-16-37-51-651/Seq2/Inj1 2025-11-03-16-54-33-134"),
                "Swab 20 degree/.../Inj1 2025-11-03-16-54-33-134") && identical(tp_trace_short_folder("G/Run1"), "G/Run1"))
set.seed(7)
dna <- paste(sample(c("A", "C", "G", "T"), 400, TRUE), collapse = "")
rd_ok <- function(seq, qv) list(ok = TRUE, seq = seq, qv = as.integer(qv), error = "")
trd <- list(list(i = 1L, dir = "F", file = "a<b>.ab1", raw = rd_ok(dna, rep(40, 400))),
            list(i = 2L, dir = "F", file = "again.ab1", raw = rd_ok(dna, c(rep(40, 200), rep(5, 200)))),
            list(i = 3L, dir = "R", file = "r.ab1", raw = rd_ok(E$revcomp(dna), rep(40, 400))))
St <- E$tidy_settings(tp_apply_sliders(S0, list(min_length = 300)))
Sr <- St; Sr$trim_qv <- 45
cu <- tp_trace_cuts(E, "k", trd, St, Sr)
check("the cuts are the pipeline's own trimming, with your numbers and the recommended ones", {
  t2 <- E$quality_trim(dna, c(rep(40, 200), rep(5, 200)), St$trim_window, St$trim_qv)
  identical(cu$reads[[1]]$yours$start, 1L) && identical(cu$reads[[1]]$yours$end, 400L) &&
    identical(cu$reads[[2]]$yours$end, as.integer(t2$end)) && is.null(cu$reads[[1]]$rec$start) && cu$reads[[1]]$rec$length == 0
})
check("of two forward reads, the one that keeps more is marked as the one a run uses",
      isTRUE(cu$reads[[1]]$used) && !isTRUE(cu$reads[[2]]$used) && isTRUE(cu$reads[[3]]$used) && cu$reads[[1]]$others == 1)
jb <- as.character(tp_trace_join_box(E, trd, St, St))
check("the joining shown for a sample: overlap, final length, and whether it goes on to BLAST",
      grepl("joined: 400 bases overlap, 100.0 % the same", jb, fixed = TRUE) && grepl("goes on to BLAST", jb, fixed = TRUE) &&
        grepl("same result as the recommended ones", jb, fixed = TRUE))
jb2 <- as.character(tp_trace_join_box(E, trd, St, Sr))
check("... and next to it the recommended numbers, when they give something else",
      grepl("The recommended numbers", jb2, fixed = TRUE) && grepl("the whole read is cut away", jb2, fixed = TRUE))
pl <- tp_trace_payload("k", "lab", list(list(i = 1L, dir = "F", file = "<img src=x>.ab1", raw = list(ok = FALSE, error = "broken")),
                                        list(i = 2L, dir = "R", file = "one.ab1", raw = rd_ok("A", 30), trace = NULL)))
check("a read that cannot be drawn says why; a single value is still sent as a list",
      identical(pl$reads[[1]]$error, "broken") && grepl('"qv":[30]', jsonlite::toJSON(pl, auto_unbox = TRUE), fixed = TRUE) &&
        grepl("no trace", pl$reads[[2]]$error))
check("the trace viewer writes file names as text, never as HTML", {
  js <- readLines(file.path(app, "www", "taxapeak.js"))
  a <- grep("Traces on \"Your numbers\"", js, fixed = TRUE)[1]; b <- grep("When the app has been stopped", js, fixed = TRUE)[1]
  !is.na(a) && !is.na(b) && b > a + 100 && !any(grepl("innerHTML|insertAdjacentHTML|outerHTML", js[a:b]))
})

cat("\n== 10e. BLAST on this computer, type strains only, the icon ==\n")
listing <- paste('<a href="ncbi-blast-2.9.0+-x64-win64.tar.gz">', '<a href="ncbi-blast-2.10.0+-x64-win64.tar.gz">',
                 '<a href="ncbi-blast-2.10.0+-x64-win64.tar.gz.md5">', '<a href="ncbi-blast-2.17.0+-x64-linux.tar.gz">',
                 '<a href="ncbi-blast-2.10.0+-x64-win64.zip">')
check("the newest BLAST+ archive for this kind of computer is picked from NCBI's folder (2.10 is newer than 2.9)",
      identical(tp_blast_pick_archive(listing, "x64-win64"), "ncbi-blast-2.10.0+-x64-win64.tar.gz") &&
        identical(tp_blast_pick_archive(listing, "x64-linux"), "ncbi-blast-2.17.0+-x64-linux.tar.gz") && is.null(tp_blast_pick_archive(listing, "aarch64-linux")))
check("NCBI's checksum files are read", identical(tp_md5_from_file("D41D8CD98F00B204E9800998ECF8427E  ncbi-blast.tar.gz\n"), "d41d8cd98f00b204e9800998ecf8427e") &&
        is.na(tp_md5_from_file("<html>not found</html>")))
check("archives with unsafe names are not unpacked",
      tp_tar_names_safe(c("ncbi-blast-2.17.0+/bin/blastn.exe", "16S_ribosomal_RNA.nsq", "a/..b/c")) &&
        !tp_tar_names_safe("../evil") && !tp_tar_names_safe("a/../../evil") && !tp_tar_names_safe("/etc/x") && !tp_tar_names_safe("C:/x") &&
        !tp_tar_names_safe("a\\..\\b"))
check("only a download server on this computer can replace NCBI's (tests)", {
  old <- Sys.getenv("TAXAPEAK_TEST_BLAST_FTP")
  Sys.setenv(TAXAPEAK_TEST_BLAST_FTP = "http://evil.example.org"); a1 <- tp_blast_host()
  Sys.setenv(TAXAPEAK_TEST_BLAST_FTP = "http://127.0.0.1:8799"); a2 <- tp_blast_host()
  Sys.setenv(TAXAPEAK_TEST_BLAST_FTP = old)
  identical(a1, TP_BLAST_HOST) && identical(a2, "http://127.0.0.1:8799") && startsWith(TP_BLAST_HOST, "https://ftp.ncbi.nlm.nih.gov")
})
check("BLAST+ counts as there only once it has been seen to start", {
  h <- tempfile("tp_bh_"); p <- tp_blast_paths(h); dir.create(p$bin, recursive = TRUE); dir.create(p$db)
  s1 <- tp_blast_status(h)
  file.create(p$blastn); file.create(file.path(p$db, "16S_ribosomal_RNA.nal"))
  s2 <- tp_blast_status(h)
  jsonlite::write_json(list(version = "2.17.0"), p$info, auto_unbox = TRUE)
  s3 <- tp_blast_status(h)
  !s1$ready && !s2$program && s2$db && s3$ready && is.null(tp_blast_run_info(tempfile())) && identical(tp_blast_run_info(h)$db, "16S_ribosomal_RNA")
})
check("the BLAST lesson says what happens when BLAST runs on this computer", {
  L <- tp_lessons_for_local_blast(tp_lessons(E))
  txt <- unlist(lapply(L, function(l) l$paras))
  !any(grepl(TP_LESSON_NCBI_WAIT, txt)) && any(grepl("On this computer", txt, fixed = TRUE)) && length(L) == length(tp_lessons(E))
})
check("the progress names where BLAST runs", {
  ln <- c(" STEP 6  |  Comparing sequences with NCBI (BLAST)", "    4 sequence(s) to BLAST on this computer with BLAST+ (1 batch(es) - seconds, no NCBI queue).")
  p6 <- tp_parse_progress(ln, TRUE, TRUE)
  p6$step == 6 && grepl("BLAST+ on this computer: 4 sequences", p6$detail, fixed = TRUE) &&
    identical(tp_step_names(TRUE)[6], "BLAST on this computer") && identical(tp_step_names(FALSE)[6], "BLAST at NCBI")
})
check("a very long NCBI queue is explained, with the way out", {
  w <- tp_rtoe_warning(c("x", "  submitted 7 sequence(s), RID H4G7N2RA014 (NCBI estimate ~16495 s)"))
  !is.null(w) && grepl("On this computer", as.character(w), fixed = TRUE) && is.null(tp_rtoe_warning("(NCBI estimate ~300 s)"))
})
# the runner changes a few words in its copy of the pipeline (engine/run_pipeline.R); each must still be in the pipeline
rp <- parse(file.path(app, "engine", "run_pipeline.R"))
swaps <- list()
find_swaps <- function(e) if (is.call(e)) {
  if (identical(e[[1]], as.name(".tp_swap_text"))) swaps[[length(swaps) + 1]] <<- e
  parts <- as.list(e)
  for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) find_swaps(parts[[i]])
}
for (e in rp) find_swaps(e)
strings_in <- function(f) {
  out <- character(0)
  w <- function(e) {
    if (is.character(e)) out <<- c(out, e)
    else if (is.call(e)) { parts <- as.list(e); for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) w(parts[[i]]) }
  }
  w(body(f)); out
}
check("every text the runner replaces (BLAST on this computer, type strains only) is still in the pipeline", {
  ok <- vapply(swaps, function(s) {
    fn <- as.character(s[[2]]); if (fn %in% c(".tp_rab", ".tp_rab2")) fn <- "run_all_blast"
    any(grepl(eval(s[[3]], envir = baseenv()), strings_in(E[[fn]]), fixed = TRUE))
  }, TRUE)
  length(swaps) >= 4 && all(ok)
})
check("type strains only: the Entrez filter NCBI documents for sequences from type material",
      any(vapply(swaps, function(s) identical(as.character(s[[2]]), "blast_submit") && identical(eval(s[[4]]), "\"sequence from type\"[filter]"), TRUE)))
ico <- file.path(app, "www", "taxapeak.ico")
check("the Windows icon: 16 to 256 px, small sizes as classic bitmaps (what Desktop shortcuts read on every Windows)", {
  b <- readBin(ico, "raw", file.size(ico)); n <- as.integer(b[5]) + 256L * as.integer(b[6])
  kinds <- vapply(seq_len(n), function(k) {
    e <- 7 + 16 * (k - 1); off <- sum(as.numeric(b[(e + 12):(e + 15)]) * 256^(0:3))
    png <- identical(b[(off + 1):(off + 4)], as.raw(c(0x89, 0x50, 0x4e, 0x47)))
    if (as.integer(b[e]) == 0L) png else !png
  }, TRUE)
  all(kinds) && all(c(16L, 24L, 32L, 48L, 256L) %in% tp_ico_sizes(ico))
})
check("the setup makes the shortcuts with setup\\shortcut.ps1 (step 5) and still gets BLAST+ when it is missing", {
  ps <- paste(readLines(file.path(ROOT, "setup", "setup.ps1")), collapse = "\n")
  grepl("& (Join-Path $here 'shortcut.ps1') -Log $log", ps, fixed = TRUE) && grepl("get_blast.R') '--if-missing'", ps, fixed = TRUE)
})
check("the shortcuts point to a copy of the logo named by its fingerprint, in the profile (a path Windows has never drawn), and Windows is told", {
  sc <- paste(readLines(file.path(ROOT, "setup", "shortcut.ps1")), collapse = "\n")
  grepl("GetFolderPath('Desktop')", sc, fixed = TRUE) && grepl("GetFolderPath('Programs')", sc, fixed = TRUE) &&
    grepl("Join-Path $env:LOCALAPPDATA 'TaxaPeak\\icons'", sc, fixed = TRUE) && grepl("'taxapeak-' + $hash.Substring(0, 8) + '.ico'", sc, fixed = TRUE) &&
    grepl("WriteAllBytes", sc, fixed = TRUE) && grepl("$link.IconLocation = $want", sc, fixed = TRUE) && grepl("SHChangeNotify", sc, fixed = TRUE) &&
    grepl("ie4uinit.exe", sc, fixed = TRUE) && grepl("if ($link.TargetPath -ne $target) { continue }", sc, fixed = TRUE)
})
check("each start of TaxaPeak on Windows brings its own shortcuts' logo up to date, in the background (setup/launch.R)", {
  la <- paste(readLines(file.path(ROOT, "setup", "launch.R")), collapse = "\n")
  grepl('.Platform$OS.type == "windows"', la, fixed = TRUE) && grepl('"shortcut.ps1"', la, fixed = TRUE) && grepl('"-Repair"', la, fixed = TRUE) &&
    grepl("wait = FALSE", la, fixed = TRUE)
})
pwsh <- Sys.getenv("TAXAPEAK_PWSH", ""); if (!nzchar(pwsh)) pwsh <- unname(Sys.which("pwsh"))
if (nzchar(pwsh)) {
  ps_out <- processx::run(pwsh, c("-NoProfile", "-NonInteractive", "-File", file.path(ROOT, "tests", "test_shortcut.ps1")), error_on_status = FALSE, timeout = 120)
  check(sprintf("setup\\shortcut.ps1 run with stand-in shortcuts (PowerShell %s): %s", sub("\\s.*", "", trimws(processx::run(pwsh, c("-NoProfile", "-c", "$PSVersionTable.PSVersion.ToString()"))$stdout)),
                regmatches(ps_out$stdout, regexpr("All [0-9]+ checks passed|[0-9]+ of [0-9]+ checks FAILED", ps_out$stdout))),
        ps_out$status == 0 && grepl("All [0-9]+ checks passed", ps_out$stdout))
} else cat("  (PowerShell not found - tests/test_shortcut.ps1 skipped)\n")
python0 <- Sys.which(c("python3", "python")); python0 <- python0[nzchar(python0)][1]
if (!is.na(python0) && all(nzchar(Sys.which(c("blastn", "blastdbcmd", "makeblastdb"))))) {
  source(file.path(ROOT, "tests", "blast_fixture.R"))
  set.seed(11)
  refs <- stats::setNames(vapply(1:3, function(i) paste(sample(c("A", "C", "G", "T"), 900, TRUE), collapse = ""), ""),
                          c("NR_115714.1 Bacillus cereus ATCC 14579 16S ribosomal RNA, partial sequence",
                            "NR_036904.1 Staphylococcus epidermidis strain ATCC 14990 16S ribosomal RNA, partial sequence",
                            "NR_075062.2 Micrococcus luteus strain NCTC 2665 16S ribosomal RNA, complete sequence"))
  fxd <- tempfile("tp_blastfx_"); dir.create(fxd)
  www <- tp_make_blast_fixture(fxd, refs)
  fport <- 8800 + sample(0:90, 1)
  fsrv <- processx::process$new(python0, c("-m", "http.server", fport, "--bind", "127.0.0.1", "--directory", www))
  Sys.sleep(1.5)
  bhome <- tempfile("tp_bhome_")
  gb <- function(...) processx::run(tp_rscript(), c(file.path(ROOT, "setup", "get_blast.R"), ...), error_on_status = FALSE,
                                    env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
                                            TAXAPEAK_TEST_BLAST_FTP = sprintf("http://127.0.0.1:%d", fport), TAXAPEAK_BLAST_HOME = bhome))
  g1 <- gb()
  st <- tp_blast_status(bhome)
  check("BLAST+ and the 16S database are downloaded, checked against the checksums and set up",
        g1$status == 0 && grepl("\nDONE\n", g1$stdout) && st$ready && identical(st$version, "2.12.0") && isTRUE(st$db_seqs == 3) &&
          grepl("matches NCBI's checksum", g1$stdout) && grepl("ncbi-blast-2.12.0+", g1$stdout, fixed = TRUE))
  check("the setup does nothing when everything is there already", {
    g2 <- gb("--if-missing"); g2$status == 0 && grepl("already on this computer", g2$stdout) && !grepl("Downloading", g2$stdout)
  })
  check("a download that does not match NCBI's checksum is refused and the old copy kept", {
    md5f <- file.path(www, "blast", "db", "16S_ribosomal_RNA.tar.gz.md5"); good <- readLines(md5f)
    writeLines("0123456789abcdef0123456789abcdef  16S_ribosomal_RNA.tar.gz", md5f)
    g3 <- gb("--db"); writeLines(good, md5f)
    g3$status != 0 && grepl("does not match NCBI's checksum", g3$stdout) && tp_blast_status(bhome)$ready
  })
  check("BLAST+ that does not start is not kept, and the working copy stays", {
    arc <- list.files(file.path(www, "blast", "executables", "blast+", "LATEST"), pattern = "2\\.12\\.0.*tar\\.gz$", full.names = TRUE)
    saved <- tempfile(); file.copy(arc, saved)
    st2 <- tempfile("tp_badbin_"); top <- "ncbi-blast-2.12.0+"; dir.create(file.path(st2, top, "bin"), recursive = TRUE)
    writeLines(c("#!/bin/sh", "exit 3"), file.path(st2, top, "bin", "blastn")); Sys.chmod(file.path(st2, top, "bin", "blastn"), "0755")
    old <- setwd(st2); utils::tar(arc, files = top, compression = "gzip", tar = "internal"); setwd(old)
    writeLines(sprintf("%s  %s", unname(tools::md5sum(arc)), basename(arc)), paste0(arc, ".md5"))
    g4 <- gb("--program")
    file.copy(saved, arc, overwrite = TRUE); writeLines(sprintf("%s  %s", unname(tools::md5sum(arc)), basename(arc)), paste0(arc, ".md5"))
    .Platform$OS.type == "windows" || (g4$status != 0 && grepl("does not start", g4$stdout) && tp_blast_version(tp_blast_paths(bhome)$blastn)$ok)
  })
  invisible(fsrv$kill())
} else cat("  (BLAST+ or Python 3 not found here - the download of BLAST+ is not tested)\n")

cat("\n== 10f. Names: how they are read, names that are the same, single reads, drawing, big trees ==\n")
rd <- function(f) { v <- tp_pair_read_view(f, character(0), list()); c(v$dir %||% NA, v$name %||% NA) }
names_ok <- list(
  c("F122025-11-03-16-55-020116-55-02StdSeq50_POP7_Z.ab1", "F", "12"), c("60F2025-11-27-17-45-190117-45-19StdSeq50_POP7_Z.ab1", "F", "60"),
  c("R082025-10-30-16-29-381016-29-38StdSeq50_POP7_Z.ab1", "R", "8"), c("Swab12F.ab1", "F", "Swab12"), c("F_Swab12.ab1", "F", "Swab12"),
  c("S12_ITS4.ab1", "R", "S12"), c("S12_fD1.ab1", "F", "S12"), c("S12_rP2_B03.ab1", "R", "S12"), c("Sample-12-forward - Copy.ab1", "F", "Sample-12"),
  c("2025-11-03_S7_27F_A01.ab1", "F", "S7"), c("KD001_A01_27F.ab1", "F", "KD001"), c("Tube15.GoFw.ab1", "F", "Tube15"),
  c("16S-S12-R_B01_002.ab1", "R", "16S-S12"), c("Copy of S3_1492R.ab1", "R", "S3"), c("S3_1492R (2).ab1", "R", "S3"), c("isolate7.ab1", NA, "isolate7"))
bad_names <- Filter(function(x) !identical(rd(x[1]), c(x[2], x[3])), names_ok)
check(sprintf("TaxaPeak reads sample and direction from %d kinds of names (dates, copies, wells, primers, glued words)%s", length(names_ok),
              if (length(bad_names)) paste(":", paste(vapply(bad_names, `[`, "", 1), collapse = ", ")) else ""), !length(bad_names))
un <- tp_unique_names(c("1", "1", "1", "12", "7", "s5", "S5", "3", "3"),
                      c("swab room temp/Swab 5 to 8_Run 2025-08-06-15-39-51-549/Seq2/Inj1 2025-08-06-15-52-18-331",
                        "swab room temp/Swab 1 to 8 Run 2025-08-13-03-53-06-491/Seq2/Inj1 2025-08-13-04-27-18-875",
                        "Swab 20 degree/Swab 1 to 11_Run - Copy/Seq2/Inj8 2025-10-30-16-29-12-107", "Run1/Plate1", "Run1/Plate1",
                        "A/x 2025-01-02-10-11-12-333", "A/x 2025-01-02-10-11-13-333", "same", "same"))
check("names that are the same get the folder they are in, the date of a time stamp where that is enough",
      identical(un[1:3], c("1 (Inj1 2025-08-06)", "1 (Inj1 2025-08-13)", "1 (Inj8 2025-10-30)")) && identical(un[4:5], c("12", "7")))
check("... the whole folder where the date is not enough (case does not make names different), numbers only in the very same folder",
      identical(un[6:7], c("s5 (x 2025-01-02-10-11-12-333)", "S5 (x 2025-01-02-10-11-13-333)")) && identical(un[8:9], c("3 (same) #1", "3 (same) #2")) &&
        !anyDuplicated(tolower(un)))
check("... and if the folder it is in is the same too, the folder above it, until they differ",
      identical(tp_unique_names(c("12", "12", "12"), c("Run1/Plate1", "Run2/Plate1", "Run2/Plate2")), c("12 (Run1/Plate1)", "12 (Run2/Plate1)", "12 (Plate2)")))
resN <- list(pairs = data.frame(Sample_Key = c("S0001", "S0002", "S0003"), Sample_ID = c("1", "1", "2"), Folder = c("a/Inj1", "b/Inj1", "a/Inj1"),
                                Group = "G", Pass = TRUE, Reads = "F + R", Method = "Consensus F+R", Length = 1400, Overlap_bp = 300, Bases_Corrected = 0,
                                Pct_Ambiguous = 0, Errors_per_kb = 1, Fail_Reason = "", Note = "", stringsAsFactors = FALSE),
             identification = data.frame(Sample_Key = c("S0002", "S0001"), Group = "G", Sample_ID = c("1", "1"), Assigned_Name = c("Bacillus", NA),
                                         Assigned_Rank = c("Genus", NA), Confidence = "High", Best_Identity = 99, Query_Cover = 100, Sequence_Length = 1400,
                                         Note = "", stringsAsFactors = FALSE))
resN <- tp_add_names(resN)
check("results get a name per sample, used in the tables, the sample list and the tree",
      identical(resN$pairs$Name, c("1 (a/Inj1)", "1 (b/Inj1)", "2")) && identical(resN$identification$Name, c("1 (b/Inj1)", "1 (a/Inj1)")) &&
        identical(tp_names_table(resN)$Sample, c("1 (b/Inj1)", "1 (a/Inj1)")) && identical(tp_qc_table(resN)$Sample[1], "1 (a/Inj1)") &&
        grepl("1 (b/Inj1)", names(tp_sample_choices(resN))[2], fixed = TRUE))
resS <- list(settings = list(min_single_read = 800),
             pairs = data.frame(Pass = c(FALSE, FALSE, FALSE, FALSE, TRUE), Reads = c("F only", "F + R", "R only", "F + R", "F + R"),
                                Fail_Reason = c("Too short: best trimmed read 714 bp < 800 bp (single read minimum) | only one direction available",
                                                "Too short: best trimmed read 612 bp < 800 bp (single read minimum)", "Too short: best trimmed read 371 bp < 800 bp (single read minimum)",
                                                "Too many ambiguous bases (3.1% > 2%)", ""), stringsAsFactors = FALSE))
ss <- tp_short_samples(resS)
check("samples that failed only for their length are counted, with how many a lower minimum would let through",
      ss$n == 3 && ss$single == 2 && identical(unname(ss$at), c(1, 2, 2)) && identical(names(ss$at), c("700", "600", "500")) &&
        grepl("3 samples failed only because they were too short", as.character(tp_short_hint(resS))) &&
        grepl("1 would be long enough with a minimum of 700 bp", as.character(tp_short_hint(resS))) && is.null(tp_short_samples(list(pairs = resS$pairs[5, ]))))
check("drawing options are checked: unknown or broken values fall back, numbers are kept inside their range", {
  d <- tp_draw_fit(list(arms = "<script>", slant = "yes", stretch = 7, line = -2, space = "x", order = c("a", "b"), boot_min = "70", scale_bar = FALSE))
  identical(d$arms, "tips") && identical(d$slant, FALSE) && d$stretch == 1 && d$line == 0.5 && d$space == 1 && identical(d$order, "built") &&
    d$boot_min == 70 && identical(d$scale_bar, FALSE) && identical(tp_draw_fit(NULL), TP_DRAW) &&
    identical(tp_draw_fit(list(arms = "<x>", line = 3), base = tp_draw_fit(list(arms = "even")))[c("arms", "line")], list(arms = "even", line = 3))
})
set.seed(11)
base16 <- paste(sample(c("A", "C", "G", "T"), 1400, TRUE), collapse = "")
mut16 <- function(s, k) { x <- strsplit(s, "")[[1]]; i <- sample(length(x), k); x[i] <- sample(c("A", "C", "G", "T"), k, TRUE); paste(x, collapse = "") }
fam <- vapply(1:4, function(i) mut16(base16, 120), "")
seq300 <- vapply(1:300, function(i) substr(mut16(fam[(i - 1) %% 4 + 1], sample(2:25, 1)), sample(1:40, 1), 1400 - sample(0:150, 1)), "")
rows300 <- data.frame(Key = sprintf("S%04d", 1:300), Label = sprintf("S%04d | %d", 1:300, 1:300), Kind = "sample", Group = rep(c("A", "B"), 150),
                      Genus = "g", ID = as.character(1:300), Name = "", Sequence = seq300, stringsAsFactors = FALSE)
t300 <- system.time(tr300 <- tryCatch(tp_tree_run(rows300, "nj", "K80", 0), error = function(e) e))[["elapsed"]]
check(sprintf("a tree of 300 sequences is built (%.0f s here); 301 are refused; maximum likelihood is allowed up to 300", t300),
      TP_TREE_MAX == 300 && TP_TREE_MAX_ML == 300 && !inherits(tr300, "error") && ape::Ntip(tr300$tree) == 300 &&
        inherits(try(tp_tree_run(rows300[c(1:300, 1), ]), silent = TRUE), "try-error"))
if (!inherits(tr300, "error")) {
  st300 <- tp_tree_style_fit(NULL, tr300$tips)
  r300 <- tp_root_tree(tr300$tree, "midpoint")
  draw_ok <- function(view, d) {
    st300$draw <- tp_draw_fit(utils::modifyList(TP_DRAW, d))
    f <- tempfile(fileext = ".png"); grDevices::png(f, 900, tp_tree_height(300, view, 0, st300$draw$space))
    ok <- tryCatch({ tp_plot_tree(r300, tr300$tips, view, TRUE, style = st300); TRUE }, error = function(e) FALSE)
    xl <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)$x.lim
    grDevices::dev.off(); list(ok = ok && file.size(f) > 5000, xlim = xl)
  }
  a1 <- draw_ok("cladogram", list()); a2 <- draw_ok("cladogram", list(arms = "even")); a3 <- draw_ok("cladogram", list(arms = "even", stretch = 0.4))
  a4 <- draw_ok("cladogram", list(slant = TRUE, order = "large", line = 3)); a5 <- draw_ok("phylogram", list(align = TRUE, order = "small", space = 1.5, scale_bar = FALSE))
  check("the cladogram can be drawn with arms by the number of sequences or in even steps, shorter arms, slanted, in another order",
        a1$ok && a2$ok && a3$ok && a4$ok && a5$ok && max(a3$xlim) > 2 * max(a2$xlim))
  check("more space between the names makes the tree taller, on the page and in a picture; a long tree may be up to 250 cm",
        tp_tree_height(300, "phylogram", 0, 1.5) > tp_tree_height(300, "phylogram", 0, 1) &&
          tp_picture_height("tree", 300, "phylogram", 8, 17.4, 0, 1) > 120 && tp_picture_height("tree", 300, "phylogram", 8, 17.4, 0, 2) <= TP_PICTURE_MAX_H &&
          tp_picture_check("svg", 17.4, 200, 350)$ok && !tp_picture_check("svg", 17.4, 260, 350)$ok && !tp_picture_check("tiff", 17.4, 200, 1200)$ok)
  check("the drawing is kept with the names and colours in the results folder and read back the same", {
    d300 <- tempfile("tp_draw_"); dir.create(d300)
    st300$draw <- tp_draw_fit(list(arms = "even", stretch = 0.55, line = 2.25, space = 1.3, align = TRUE, order = "large", boot_min = 90, slant = TRUE, scale_bar = FALSE))
    tp_tree_style_write(st300, d300)
    back <- tp_tree_style_fit(tp_tree_style_read(d300), tr300$tips)
    identical(back$draw, st300$draw)
  })
}

# ---------------------------------------------------------------- with real reads

cat("\n== 10g. Reading names folder by folder (0.4.3) ==\n")
sx <- function(n, f, r, sample) list(files = c(f, r), sample = c(sample, sample), dir = rep(c("F", "R"), each = length(n)))
his <- "2025-10-30-16-29-380816-29-38StdSeq50_POP7_Z.ab1"; his1 <- "2025-10-27-16-59-040116-59-04StdSeq50_POP7_Z.ab1"
hisB <- "2025-11-27-17-45-190317-45-19StdSeq50_POP7_Z.ab1"; pad <- function(i) sprintf("%02d", i)
corpus <- list(
  his_F_number = sx(1:12, paste0("F", pad(1:12), his), paste0("R", pad(1:12), his), as.character(1:12)),
  his_single_digits = sx(1:9, paste0("F", 1:9, his1), paste0("R", 1:9, his1), as.character(1:9)),
  his_number_F = sx(60:71, paste0(60:71, "F", hisB), paste0(60:71, "R", hisB), as.character(60:71)),
  his_three_digits = sx(100:105, paste0(100:105, "F", hisB), paste0(100:105, "R", hisB), as.character(100:105)),
  primer_and_well = sx(1:8, sprintf("S%d_27F_A%02d.ab1", 1:8, 1:8), sprintf("S%d_1492R_B%02d.ab1", 1:8, 1:8), paste0("S", 1:8)),
  primer_hyphen = sx(1:6, sprintf("S%d-27F.ab1", 1:6), sprintf("S%d-1492R.ab1", 1:6), paste0("S", 1:6)),
  number_primer = sx(1:10, sprintf("%d_27F.ab1", 1:10), sprintf("%d_1492R.ab1", 1:10), as.character(1:10)),
  primer_first = sx(1:5, sprintf("27F_S%d.ab1", 1:5), sprintf("1492R_S%d.ab1", 1:5), paste0("S", 1:5)),
  word_F_R = sx(1:5, sprintf("Isolate%d_F.ab1", 11:15), sprintf("Isolate%d_R.ab1", 11:15), paste0("Isolate", 11:15)),
  spaces_forward = sx(1:4, sprintf("Isolate %d forward.ab1", 1:4), sprintf("Isolate %d reverse.ab1", 1:4), paste0("Isolate-", 1:4)),
  fwd_rev = sx(1:6, sprintf("%d_fwd.ab1", 1:6), sprintf("%d_rev.ab1", 1:6), as.character(1:6)),
  label_16S = sx(1:5, sprintf("BS-%d_16S-F_C%02d.ab1", 1:5, 1:5), sprintf("BS-%d_16S-R_D%02d.ab1", 1:5, 1:5), paste0("BS-", 1:5)),
  premixed = sx(1:4, sprintf("KP%d-27F_premixed.ab1", 1:4), sprintf("KP%d-1492R_premixed.ab1", 1:4), paste0("KP", 1:4)),
  order_number = sx(1:4, sprintf("HN00195723_S%d_27F.ab1", 1:4), sprintf("HN00195723_S%d_1492R.ab1", 1:4), paste0("S", 1:4)),
  abi_default = sx(1:4, sprintf("S%dF_A%02d_%02d.ab1", 1:4, 1:4, 1:4), sprintf("S%dR_B%02d_%02d.ab1", 1:4, 1:4, 5:8), paste0("S", 1:4)),
  well_first = sx(1:4, sprintf("A%02d_S%d_F.ab1", 1:4, 1:4), sprintf("B%02d_S%d_R.ab1", 1:4, 1:4), paste0("S", 1:4)),
  media_names = sx(1:3, c("R2A-5_F.ab1", "NA-12_F.ab1", "TSA-3_F.ab1"), c("R2A-5_R.ab1", "NA-12_R.ab1", "TSA-3_R.ab1"), c("R2A-5", "NA-12", "TSA-3")),
  root_field_codes = sx(1:4, c("R1-3_27F.ab1", "R1-4_27F.ab1", "F2-1_27F.ab1", "F2-2_27F.ab1"), c("R1-3_1492R.ab1", "R1-4_1492R.ab1", "F2-1_1492R.ab1", "F2-2_1492R.ab1"),
                        c("R1-3", "R1-4", "F2-1", "F2-2")),
  glued_letter = sx(1:5, sprintf("S%dF.ab1", 10:14), sprintf("S%dR.ab1", 10:14), paste0("S", 10:14)),
  camel_label = sx(1:3, sprintf("Tube%d.GoFw.ab1", 15:17), sprintf("Tube%d.GoRv.ab1", 15:17), paste0("Tube", 15:17)),
  its_primers = sx(1:3, sprintf("Fungi%d_ITS1.ab1", 1:3), sprintf("Fungi%d_ITS4.ab1", 1:3), paste0("Fungi", 1:3)),
  m13_primers = sx(1:3, sprintf("Clone%d_M13F.ab1", 1:3), sprintf("Clone%d_M13R.ab1", 1:3), paste0("Clone", 1:3)),
  copies = list(files = c("S1_27F (2).ab1", "Copy of S2_27F.ab1", "S3_27F - Copy.ab1", "S1_1492R.ab1", "S2_1492R.ab1", "S3_1492R.ab1"),
                sample = c("S1", "S2", "S3", "S1", "S2", "S3"), dir = c("F", "F", "F", "R", "R", "R")),
  date_first = sx(1:3, sprintf("2024-05-03_S%d_F.ab1", 1:3), sprintf("2024-05-03_S%d_R.ab1", 1:3), paste0("S", 1:3)),
  pcr_style = sx(1:4, sprintf("0326_0727_001_PCR_A%d_27F_D%02d.ab1", 1:4, 1:4), sprintf("0326_0727_001_PCR_A%d_1492R_E%02d.ab1", 1:4, 1:4), paste0("A", 1:4)),
  named_like_wells = sx(1:6, sprintf("A%02d_F.ab1", 1:6), sprintf("A%02d_R.ab1", 1:6), sprintf("A%02d", 1:6)),
  primer_F1_R1 = sx(1:4, sprintf("S%d_F1.ab1", 12:15), sprintf("S%d_R1.ab1", 12:15), paste0("S", 12:15)),
  glued_F1_R1 = sx(1:4, sprintf("S%dF1.ab1", 12:15), sprintf("S%dR1.ab1", 12:15), paste0("S", 12:15)),
  lower_case = sx(1:3, sprintf("s%df.ab1", 1:3), sprintf("s%dr.ab1", 1:3), paste0("s", 1:3)),
  fD1_rP2 = sx(1:3, sprintf("B%d_fD1.ab1", 7:9), sprintf("B%d_rP2.ab1", 7:9), paste0("B", 7:9)),
  dots = sx(1:3, sprintf("S.%d.F.ab1", 1:3), sprintf("S.%d.R.ab1", 1:3), paste0("S-", 1:3)),
  reverse_only = list(files = c("S1_1492R.ab1", "S2_1492R.ab1", "S3_1492R.ab1"), sample = c("S1", "S2", "S3"), dir = c("R", "R", "R")),
  leaf_names = sx(1:3, sprintf("LEAF%d_F.ab1", 1:3), sprintf("LEAF%d_R.ab1", 1:3), paste0("LEAF", 1:3)),
  leading_zeros = sx(1:4, sprintf("%03d_F.ab1", 1:4), sprintf("%03d_R.ab1", 1:4), as.character(1:4)),
  mixed_folder = list(files = c("Bact_S12_27F_A01.ab1", "Bact_S12_1492R_B01.ab1", "x-70-fwd.ab1", "x-70-rev.ab1", "Tube15.GoFw.ab1", "Tube15.GoRv.ab1",
                                "Tube16.GoFw.ab1", "Tube16.GoRv.ab1", "lonely_27F.ab1"),
                      sample = c("Bact-S12", "Bact-S12", "x-70", "x-70", "Tube15", "Tube15", "Tube16", "Tube16", "lonely"), dir = c("F", "R", "F", "R", "F", "R", "F", "R", "F")),
  one_read_missing = list(files = c(paste0("F", pad(1:4), his), paste0("R", pad(1:3), his)), sample = as.character(c(1:4, 1:3)), dir = c(rep("F", 4), rep("R", 3))),
  sample_with_F_inside = sx(1:3, sprintf("FS%d_27F.ab1", 1:3), sprintf("FS%d_1492R.ab1", 1:3), paste0("FS", 1:3)))
n_all <- 0; n_tp <- 0; n_pipe <- 0; tp_miss <- character(0); worse <- character(0)
for (nm in names(corpus)) {
  x <- corpus[[nm]]
  r <- tp_read_folder(x$files)$reads
  ok <- !is.na(r$dir) & r$dir == x$dir & tp_name_key(r$name) == tp_name_key(x$sample)
  base <- tools::file_path_sans_ext(x$files)
  p <- E$parse_names(base, E$rank_patterns(base, S0$name_patterns, ""))
  okp <- !is.na(p$id) & p$dir %in% x$dir & p$dir == x$dir & tp_name_key(p$id) == tp_name_key(x$sample)
  n_all <- n_all + length(ok); n_tp <- n_tp + sum(ok); n_pipe <- n_pipe + sum(okp)
  if (!all(ok)) tp_miss <- c(tp_miss, sprintf("%s (%s)", nm, paste(x$files[!ok], collapse = ", ")))
  if (sum(ok) < sum(okp)) worse <- c(worse, nm)
}
check(sprintf("TaxaPeak reads sample and direction of all %d names in %d ways of naming (the pipeline's own patterns: %d)%s", n_all, length(corpus), n_pipe,
              if (length(tp_miss)) paste(":", paste(tp_miss, collapse = "; ")) else ""), !length(tp_miss) && n_tp == n_all)
check("... and never reads a folder worse than the pipeline", !length(worse))
check("your two ways of naming are found as two ways, each read in the same way in every folder", {
  f2 <- c(corpus$his_F_number$files, corpus$his_number_F$files)
  r2 <- tp_read_folder(f2)
  length(r2$rules) == 2 && setequal(vapply(r2$rules, `[[`, "", "kind"), c("lead", "trail")) && all(r2$reads$paired)
})
rl <- tp_read_folder(corpus$root_field_codes$files)
check("a well-like part that belongs to a sample stays in its name (F2-1: other names of that folder have R1 there)", "F2-1" %in% rl$reads$name)
lr2 <- tp_pair_learn("S1.top.ab1", "S1.bot.ab1", "S1")
check("a pair you make teaches a way of reading that the rest of the folder is read with",
      identical(lr2$structure$sigs, c("learned:s:2", "learned:e:1")) && {
        rr <- tp_read_folder(c("S2.top.ab1", "S2.bot.ab1", "S3.top.ab1", "S3.bot.ab1"), lr2$words, lr2$structure$sigs)$reads
        identical(rr$name, c("S2", "S2", "S3", "S3")) && identical(rr$dir, c("F", "R", "F", "R"))
      })
big <- c(sprintf("S%d_27F_A%02d.ab1", 1:300, (1:300) %% 24 + 1), sprintf("S%d_1492R_B%02d.ab1", 1:300, (1:300) %% 24 + 1))
tb <- system.time(rb <- tp_read_folder(big))[["elapsed"]]
check(sprintf("600 names in one folder are read in %.1f s (all 300 pairs)", tb), tb < 10 && sum(rb$reads$paired) == 600 && length(unique(rb$reads$name)) == 300)
# a folder the pipeline reads wrongly: R1-3_27F is read as "R, sample 1" by its F/R-first pattern
mis <- tempfile("tp_mis_"); dir.create(file.path(mis, "G", "Run1"), recursive = TRUE); dir.create(file.path(mis, "G", "Run2"))
for (nm in c("R1-3", "R1-4", "F2-1", "F2-2")) for (pr in c("27F", "1492R")) writeLines(paste(nm, pr), file.path(mis, "G", "Run1", sprintf("%s_%s.ab1", nm, pr)))
for (i in 1:3) for (d in c("F", "R")) writeLines(paste(d, i), file.path(mis, "G", "Run2", sprintf("%s%02d%s", d, i, his)))
Sm <- S0; Sm$input_dir <- mis
fm <- tp_scan(E, Sm)
ck <- tp_name_check(fm, character(0), "folder", Sm$control_pattern)
check("the pipeline's reading is checked: the folder it reads wrongly is found, the one it reads right is not",
      identical(ck$places$better, c(TRUE, FALSE)) && ck$places$pipe_pairs[1] == 0 && ck$places$pipe_clash[1] == 8 && ck$places$tp_pairs[1] == 4 &&
        ck$places$agree[2] == ck$places$reads[2] && ck$unread == 0)
check("... with examples of what each reads", grepl("F2-1_1492R.ab1: the pipeline read sample 2, forward; TaxaPeak reads sample F2-1, reverse", ck$places$examples[1], fixed = TRUE))
check("the ways of naming found are listed, with an example", nrow(ck$ways) == 2 && "the sample, and the primer (27F / 1492R)" %in% ck$ways$text &&
        "F or R first, then the sample" %in% ck$ways$text)
fm2 <- tp_apply_readings(fm, ck$readings, "folder")
check("TaxaPeak's reading of that folder: four samples with a forward and a reverse read; the other folder as the pipeline read it", {
  u <- fm2[fm2$Status == "Used", ]
  d <- tapply(u$Direction, u$Pair_Key, function(x) paste(sort(x), collapse = ""))
  all(d == "FR") && setequal(u$Sample_ID[u$Folder == "G/Run1"], c("R1-3", "R1-4", "F2-1", "F2-2")) &&
    all(startsWith(u$Name_Pattern[u$Folder == "G/Run1"], TP_READING_PATTERN)) && identical(u$Name_Pattern[u$Folder == "G/Run2"], rep("direction_first", 6))
})
check("a run then uses TaxaPeak's reading (as a choice of reads), and the record says so", {
  isTRUE(tp_choice_is_default(list(), NULL)) && tp_has_readings(fm2) && !tp_has_readings(fm) && {
    rs <- tp_choice_resolve(fm2, list(), NULL)
    d <- tp_choice_for_pipeline(fm, rs$assign, Sm)
    p <- E$parse_names(tools::file_path_sans_ext(d$File), list(chosen = TP_CHOICE_RX))
    rec <- tp_choice_record(fm2, rs)
    setequal(paste(p$id, p$dir), c(paste(rep(c("R1-3", "R1-4", "F2-1", "F2-2", "1", "2", "3"), each = 2), c("F", "R")))) &&
      sum(rec$Chosen == "automatically (TaxaPeak's reading of the name)") == 8
  }
})
check("a reading that would look like a negative control gets S- in front", {
  fn <- data.frame(File = c("NEG1_27F.ab1", "NEG1_1492R.ab1", "x_27F.ab1"), Rel_Path = c("a", "b", "c"), Folder = "G", Group = "G", Status = "Used",
                   Sample_ID = c("1", "1", "x"), Direction = c("F", "F", "F"), stringsAsFactors = FALSE)
  k2 <- tp_name_check(fn, character(0), "folder", S0$control_pattern)
  identical(k2$readings$Sample_ID[k2$readings$Rel_Path == "a"], "S-NEG1")
})
cardh <- as.character(tp_name_card(ck))
check("the card shows each way of naming, the folder read differently, and a button for it", grepl("How the file names were read", cardh, fixed = TRUE) &&
        grepl('data-name-use="1"', cardh, fixed = TRUE) && grepl("TaxaPeak: 4 pairs; the pipeline: 0 pairs, 8 reads in samples with two reads of one direction.", cardh, fixed = TRUE))
check("... once used, it says so and offers the way back", grepl("Back to the pipeline&#39;s reading|Back to the pipeline's reading", as.character(tp_name_card(ck, applied = "G/Run1"))) &&
        !grepl('data-name-use="1"', as.character(tp_name_card(ck, applied = "G/Run1")), fixed = TRUE))
hostile <- ck; hostile$ways$example_file[1] <- "<img src=x onerror=alert(1)>.ab1"; hostile$places$examples[1] <- "<script>alert(1)</script>"
hh <- as.character(tp_name_card(hostile))
check("file names in the card are shown as text, never as HTML", !grepl("<img src=x", hh, fixed = TRUE) && !grepl("<script>", hh, fixed = TRUE) &&
        grepl("&lt;img src=x", hh, fixed = TRUE))
if (nzchar(input_dir)) {
  cat("\n== 11. Your files: preview, playground, a real run against a fake NCBI ==\n")
  S <- S0; S$input_dir <- tp_path(input_dir); S$output_dir <- tempfile("tp_out_")
  files <- tp_scan(E, S)
  check("the folder is scanned", is.data.frame(files) && nrow(files) > 0)
  sm <- tp_scan_summary(files)
  check("samples are paired", sm$samples > 0 && sm$paired + sm$f_only + sm$r_only == sm$samples)
  check("the files table is built", nrow(tp_scan_table(files)) == nrow(files))
  cache <- new.env()
  keys <- tp_play_keys(files, 6)
  play <- tp_play_load(E, files, keys, cache)
  y <- tp_play_once(E, play, S)
  check("a try gives the same numbers as the script's own play_once()", {
    ref <- tp_quiet(E$play_once(tp_quiet(structure(list(files = play$files, raw = play$raw), class = "sanger_play")), E$tidy_settings(S)))
    identical(y, ref) && y$Samples == length(keys)
  })
  check("reads are kept, so a second try reads nothing again", {
    n <- 0; tp_play_load(E, files, keys, cache, function(i, m) n <<- n + 1); n == 0
  })
  swp <- tp_play_sweep(E, play, "min_length", c(500, 800), S)
  check("a range gives one row per value", nrow(swp) == 2 && all(swp$Value == c(500, 800)) && swp$Passed[1] >= swp$Passed[2])

  python <- Sys.which(c("python3", "python")); python <- python[nzchar(python)][1]
  if (is.na(python)) {
    cat("  (Python 3 not found - the run against the fake NCBI is skipped)\n")
  } else {
    port <- 8900 + sample(0:90, 1)
    srv <- processx::process$new(python, c(file.path(ROOT, "tests", "mock_ncbi_server.py"), "--port", port,
                                          "--fixtures", file.path(ROOT, "tests", "fixtures"), "--waits", "1"))
    Sys.sleep(1.5)
    Sys.setenv(TAXAPEAK_TEST_BLAST_URL = sprintf("http://127.0.0.1:%d/Blast.cgi", port),
               TAXAPEAK_TEST_EUTILS_URL = sprintf("http://127.0.0.1:%d/entrez/eutils/", port), TAXAPEAK_TEST_FAST = "1")
    S$run_blast <- TRUE; S$min_single_read <- 600; S$min_consensus_for_blast <- 600
    run <- tp_run_start(app, S, list(email = "SECRETMAIL@leaktest.org", key = "SECRETKEY0123456789abcdef"))
    seen <- integer(0)
    repeat {
      Sys.sleep(0.5); pr <- tp_run_poll(run); seen <- union(seen, pr$step)
      if (pr$status != "running" || pr$elapsed > 600) break
    }
    srv$kill()
    check("the background run finishes", pr$status == "done" && pr$exit == 0)
    check("its progress was followed step by step", all(c(3, 4, 6) %in% seen) && pr$frac == 1)
    tp_run_keep_result(run)
    res <- tp_load_results(E, S$output_dir, rds = run$result)
    check("results are loaded from the run", !is.null(res) && res$source == "app" && nrow(res$pairs) == sm$samples)
    check("the NCBI key and e-mail are in no file of the run (results folder, Excel report, saved results, temporary files)", {
      xdir <- tempfile("tp_xlsx_"); utils::unzip(file.path(S$output_dir, "Sanger_Results.xlsx"), exdir = xdir)
      txt_files <- c(list.files(S$output_dir, recursive = TRUE, full.names = TRUE), list.files(xdir, recursive = TRUE, full.names = TRUE),
                     list.files(run$run_dir, recursive = TRUE, full.names = TRUE))
      has <- function(f, pat) { b <- readBin(f, "raw", file.size(f)); length(grepRaw(pat, b, fixed = TRUE)) > 0 }
      in_rds <- vapply(grep("\\.rds$", txt_files, value = TRUE), function(f) { s <- paste(utils::capture.output(str(readRDS(f), list.len = 999)), collapse = " ")
                                                                                   grepl("SECRETKEY|SECRETMAIL", s) }, TRUE)
      !any(vapply(txt_files, has, TRUE, pat = "SECRETKEY0123456789abcdef")) && !any(vapply(txt_files, has, TRUE, pat = "SECRETMAIL")) && !any(in_rds) &&
        identical(res$settings$ncbi_api_key, "") && identical(res$settings$ncbi_email, "")
    })
    check("a saved-results file found in a folder is read only on R 4.4 or newer; otherwise the Excel report is used",
          identical(tp_load_results(E, S$output_dir)$source, if (getRversion() >= "4.4.0") "app" else "excel"))
    check("the preview of the Files page matched the real run", {
      m <- merge(files[, c("Rel_Path", "Status", "Sample_ID", "Direction")], res$files[, c("Rel_Path", "Status", "Sample_ID", "Direction")], by = "Rel_Path")
      nrow(m) == nrow(files) && all(m$Status.x == m$Status.y | grepl("better", m$Status.y)) &&
        identical(m$Sample_ID.x, m$Sample_ID.y) && identical(m$Direction.x, m$Direction.y)
    })
    check("the run used exactly the settings of the app", {
      js <- jsonlite::fromJSON(file.path(S$output_dir, "pipeline_settings.json"))
      js$min_single_read == 600 && js$trim_qv == S$trim_qv && js$id_species == S$id_species && identical(js$name_patterns, S$name_patterns)
    })
    check("the same results as the script run by hand with the same settings", {
      out2 <- tempfile("tp_out2_")
      sf <- tempfile(fileext = ".json"); S2 <- S; S2$output_dir <- out2; S2$blast_submit_delay <- 0.2; S2$blast_poll_interval <- 1
      tp_settings_json(S2, sf)
      code <- sprintf('options(sanger.no_run = TRUE); source("%s"); BLAST_URL <- "%s"; EUTILS_URL <- "%s"; r <- main(); saveRDS(r, "%s")',
                      file.path(app, "engine", "Sanger_Pipeline.R"), Sys.getenv("TAXAPEAK_TEST_BLAST_URL"), Sys.getenv("TAXAPEAK_TEST_EUTILS_URL"),
                      gsub("\\\\", "/", file.path(out2, "r.rds")))
      srv2 <- processx::process$new(python, c(file.path(ROOT, "tests", "mock_ncbi_server.py"), "--port", port,
                                             "--fixtures", file.path(ROOT, "tests", "fixtures"), "--waits", "1"))
      Sys.sleep(1.5)
      dir.create(out2)
      p <- processx::run(tp_rscript(), c("-e", code, "--args", "--input", S$input_dir, "--output", out2, "--settings", sf, "--yes"),
                         error_on_status = FALSE, env = c(Sys.getenv(), R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep), NCBI_EMAIL = "SECRETMAIL@leaktest.org"))
      srv2$kill()
      r2 <- readRDS(file.path(out2, "r.rds"))
      identical(r2$pairs$Sequence, res$pairs$Sequence) && identical(r2$pairs$Pass, res$pairs$Pass) &&
        identical(r2$identification$Assigned_Name, res$identification$Assigned_Name) &&
        identical(r2$identification$Confidence, res$identification$Confidence)
    })
    cnt <- tp_summary_counts(res)
    check("tiles add up", cnt$passed == sum(res$pairs$Pass) && cnt$species + cnt$genus + cnt$higher + cnt$none == nrow(res$identification))
    check("tables for the Results page are built", nrow(tp_names_table(res)) == nrow(res$identification) && nrow(tp_qc_table(res)) == nrow(res$pairs))
    key <- res$pairs$Sample_Key[which(res$pairs$Reads == "F + R")[1]]
    tr <- tp_sample_traces(res, key)
    check("the trace files of a sample are found", nrow(tr) == 2 && all(file.exists(tr$Path)) && all(!is.na(tr$Raw_Length)))
    check("a chromatogram can be drawn", {
      png <- tempfile(fileext = ".png"); grDevices::png(png, 1000, tp_trace_height(tr$Raw_Length[1]))
      E$draw_trace(tr$Path[1], "test", tr$Trim_Start[1], tr$Trim_End[1], tr$Raw_Length[1]); grDevices::dev.off()
      file.size(png) > 20000
    })
    of <- tp_output_files(S$output_dir, S$output_prefix)
    check("the result files are listed, Excel first", grepl("_Results\\.xlsx$", of$File[1]) && all(file.exists(of$Path)) && all(nzchar(of$What)))
    unlink(file.path(S$output_dir, TP_RESULT_FILE))
    res_x <- tp_load_results(E, S$output_dir)
    check("a folder made by the plain script (no .rds) opens from its Excel file", {
      !is.null(res_x) && res_x$source == "excel" && nrow(res_x$pairs) == nrow(res$pairs) &&
        identical(res_x$identification$Assigned_Name, res$identification$Assigned_Name) &&
        all(file.exists(tp_sample_traces(res_x, key)$Path)) && identical(res_x$pairs$Sequence, res$pairs$Sequence)
    })
    check("the samples to check are the pipeline's own list", {
      a <- tp_review_table(E, res); b <- E$review_candidates(res$files, res$pairs, res$identification, res$settings)
      identical(a$Sample_Key, b$Sample_Key)
    })
    ex <- if (!length(tp_tree_missing())) system.file("extdata", "Bacteria_175seqs.fas", package = "DECIPHER") else ""
    if (nzchar(ex)) {
      # a tree of the real samples; the "type strains" are public example 16S sequences served by the fake NCBI
      exf <- tempfile(fileext = ".fasta")
      writeLines(gsub("^([^>].*)$", "\\1", gsub("[-.]", "", readLines(ex)[seq_len(120)])), exf)
      srv3 <- processx::process$new(python, c(file.path(ROOT, "tests", "mock_ncbi_server.py"), "--port", port,
                                             "--fixtures", file.path(ROOT, "tests", "fixtures"), "--nuccore-fasta", exf))
      Sys.sleep(1.5)
      E$EUTILS_URL <- Sys.getenv("TAXAPEAK_TEST_EUTILS_URL")
      smp <- tp_tree_samples(res)
      acc <- tp_tree_ref_accessions(res, smp$Key, 1)$Accession
      fe <- tp_fetch_fasta(E, acc, res$settings, file.path(S$output_dir, "cache"))
      srv3$kill()
      check("reference sequences arrive through the pipeline's own NCBI code", nrow(fe) >= 1 && all(nchar(fe$Sequence) > 800))
      tr <- tryCatch(tp_tree_run(rbind(smp, tp_tree_refs(fe)), "nj", "K80", boot = 100, min_shared = 300, revcomp = E$revcomp), error = function(e) e)
      check("a tree of your samples and the references is built", !inherits(tr, "error") && length(tr$tree$tip.label) >= 3 && all(tr$tips$Label %in% c(smp$Label, tp_tree_refs(fe)$Label)))
      if (!inherits(tr, "error")) {
        tf <- tp_tree_write(tr, S$output_dir, S$output_prefix)
        check("its files are written into the results folder", all(file.exists(tf)))
        check("every sample is either in the tree or named as left out", setequal(c(tr$tips$Label[tr$tips$Kind == "sample"], intersect(tr$dropped, smp$Label)), smp$Label))
      }
    }
  }

  cat("\n== 12. A real run with your own choice of reads ==\n")
  rows <- tp_choice_rows(files)
  fr <- function(key, d) files$Rel_Path[files$Status == "Used" & files$Pair_Key == key & files$Direction == d][1]
  both <- rows$Key[vapply(rows$Key, function(k2) !is.na(fr(k2, "F")) && !is.na(fr(k2, "R")), TRUE)]
  ch <- list()
  ch[[both[1]]] <- list(F = "auto", R = "auto", use = FALSE)          # left out
  ch[[both[2]]] <- list(F = "none", R = "auto", use = TRUE)           # reverse read only
  r3 <- rows[rows$Key == both[3], ]                                     # its two reads, ticked and paired under a new name
  own <- list(); own[["own||1"]] <- list(Key = "own||1", Sample_ID = "mix1", Group = r3$Group, Run = r3$Run, Folder = r3$Folder)
  ch[["own||1"]] <- list(F = fr(both[3], "F"), R = fr(both[3], "R"), use = TRUE)
  rs <- tp_choice_resolve(files, ch, own)
  S3 <- S; S3$run_blast <- FALSE; S3$output_dir <- tempfile("tp_choice_out_")
  run3 <- tp_run_start(app, S3, list(email = "", key = ""), list(assign = rs$assign, record = tp_choice_record(files, rs, own)))
  repeat { Sys.sleep(0.5); pr3 <- tp_run_poll(run3); if (pr3$status != "running" || pr3$elapsed > 600) break }
  check("a run with your choice finishes", pr3$status == "done" && pr3$exit == 0)
  tp_run_keep_result(run3)
  res3 <- tp_load_results(E, S3$output_dir, rds = run3$result)
  pk <- function(p) paste(p$Folder, p$Sample_ID, sep = "||")      # the pair key of a row of results
  check("the sample you left out is not in the results, and the one with 'none' has its reverse read only", {
    p3 <- res3$pairs
    nrow(p3) == nrow(rows) - 1 && !both[1] %in% pk(p3) && identical(p3$Reads[pk(p3) == both[2]], "R only")
  })
  check("every read the run used is one you chose (or the automatic one), under its sample and direction", {
    u <- res3$files[res3$files$Status == "Used" | grepl("better", res3$files$Status), ]
    m <- merge(u[, c("Rel_Path", "Sample_ID", "Direction")], rs$assign[, c("Rel_Path", "Sample_ID", "Direction")], by = "Rel_Path")
    nrow(m) == nrow(rs$assign) && nrow(u) == nrow(rs$assign) && identical(m$Sample_ID.x, m$Sample_ID.y) && identical(m$Direction.x, m$Direction.y)
  })
  check("the pair you made is in the results under its name, and the sample its reads came from is not",
        any(res3$pairs$Sample_ID == "mix1") && identical(res3$pairs$Reads[res3$pairs$Sample_ID == "mix1"], "F + R") && !both[3] %in% pk(res3$pairs))
  if (exists("res") && !is.null(res)) check("the pair you made gives the same sequence as the same two reads paired by their names",
        identical(res3$pairs$Sequence[res3$pairs$Sample_ID == "mix1"], res$pairs$Sequence[pk(res$pairs) == both[3]]))
  if (exists("res") && !is.null(res)) check("samples you did not touch get exactly the same sequence as in the run without a choice", {
    same <- setdiff(pk(res$pairs), both[1:3])
    a1 <- res$pairs[match(same, pk(res$pairs)), ]; a3 <- res3$pairs[match(same, pk(res3$pairs)), ]
    length(same) > 3 && identical(a1$Sequence, a3$Sequence)
  })
  check("the list of which read went into which sample is saved with the results",
        file.exists(file.path(S3$output_dir, "TaxaPeak_read_choice.csv")) &&
          "left out by you" %in% utils::read.csv(file.path(S3$output_dir, "TaxaPeak_read_choice.csv"))$Chosen)

  cat("\n== 12b. A real run with TaxaPeak's reading of names the pipeline reads wrongly ==\n")
  # three of your samples, copied under names the pipeline's F/R-first pattern reads wrongly (R1-3_27F = "R, sample 1")
  mis12 <- tempfile("tp_mis12_"); dir.create(file.path(mis12, "G", "Run1"), recursive = TRUE)
  new_names <- c("R1-3", "R1-4", "F2-1")
  for (k in seq_along(new_names)) {
    file.copy(files$Full_Path[files$Rel_Path == fr(both[k + 3], "F")], file.path(mis12, "G", "Run1", paste0(new_names[k], "_27F.ab1")))
    file.copy(files$Full_Path[files$Rel_Path == fr(both[k + 3], "R")], file.path(mis12, "G", "Run1", paste0(new_names[k], "_1492R.ab1")))
  }
  S12 <- S; S12$input_dir <- mis12; S12$run_blast <- FALSE; S12$output_dir <- tempfile("tp_mis12_out_")
  f12 <- tp_scan(E, S12)
  ck12 <- tp_name_check(f12, character(0), "folder", S12$control_pattern)
  check("the pipeline reads these names wrongly (no pair), TaxaPeak reads three pairs", isTRUE(ck12$places$better[1]) && ck12$places$pipe_pairs[1] == 0 &&
          ck12$places$tp_pairs[1] == 3)
  f12b <- tp_apply_readings(f12, ck12$readings, "folder")
  rs12 <- tp_choice_resolve(f12b, list(), NULL)
  run12 <- tp_run_start(app, S12, list(email = "", key = ""), list(assign = rs12$assign, record = tp_choice_record(f12b, rs12)))
  repeat { Sys.sleep(0.5); pr12 <- tp_run_poll(run12); if (pr12$status != "running" || pr12$elapsed > 600) break }
  check("a run with TaxaPeak's reading finishes", pr12$status == "done" && pr12$exit == 0)
  tp_run_keep_result(run12)
  res12 <- tp_load_results(E, S12$output_dir, rds = run12$result)
  check("the results have the three samples under TaxaPeak's names, each joined from its forward and reverse read",
        !is.null(res12) && setequal(res12$pairs$Sample_ID, new_names) && all(res12$pairs$Reads == "F + R"))
  if (exists("res") && !is.null(res)) check("... with exactly the sequences the same reads give under their own names",
        identical(res12$pairs$Sequence[match(new_names, res12$pairs$Sample_ID)], res$pairs$Sequence[match(both[4:6], pk(res$pairs))]))
  check("the record saved with the results says the names were read by TaxaPeak",
        all(utils::read.csv(file.path(S12$output_dir, "TaxaPeak_read_choice.csv"))$Chosen == "automatically (TaxaPeak's reading of the name)"))

  cat("\n== 13. Traces of your reads; BLAST on this computer; type strains only ==\n")
  tk13 <- tp_trace_samples(files)
  check("every sample of your folder can be looked at on 'Your numbers'", length(tk13) == sm$samples)
  rd13 <- tp_trace_load(E, files, tk13[[1]], cache)
  check("its reads come with their four dye traces and the peak of every base", length(rd13) >= 1 && all(vapply(rd13, function(r) {
    t <- r$trace
    !is.null(t) && length(unique(lengths(t[c("A", "C", "G", "T")]))) == 1 && t$step >= 1 && length(t$ploc) >= nchar(r$raw$seq) - 2 && all(t$ploc >= t$x0)
  }, TRUE)))
  check("at a good base the highest trace is the base called there (dyes and peaks are matched correctly)", all(vapply(rd13, function(r) {
    t <- r$trace; n <- min(nchar(r$raw$seq), length(t$ploc)); good <- which(r$raw$qv[seq_len(n)] >= 30)
    if (length(good) < 50) return(TRUE)
    k <- (t$ploc[good] - t$x0) %/% t$step + 1
    m <- cbind(A = t$A[k], C = t$C[k], G = t$G[k], T = t$T[k])
    mean(colnames(m)[max.col(m, ties.method = "first")] == strsplit(r$raw$seq, "")[[1]][good]) > 0.95
  }, TRUE)))
  check("what the page gets for one sample is small", nchar(jsonlite::toJSON(tp_trace_payload(tk13[[1]], "x", rd13), auto_unbox = TRUE)) < 700000)
  if (exists("res") && !is.null(res)) check("for every sample, the trimming and joining shown on 'Your numbers' is what the run did", {
    St13 <- E$tidy_settings(S)
    all(vapply(tk13, function(k13) {
      rr <- tp_trace_load(E, files, k13, cache)
      j <- tp_trace_join(E, rr, St13)
      p <- res$pairs[paste(res$pairs$Folder, res$pairs$Sample_ID, sep = "||") == k13, ]
      f <- res$files[match(vapply(rr, function(x) x$path, ""), res$files$Full_Path), ]
      cuts <- tp_trace_cuts(E, k13, rr, St13, St13)$reads
      nrow(p) == 1 && identical(j$cons$Method, p$Method) && isTRUE(j$cons$Length == p$Length) && identical(isTRUE(j$cons$Pass), isTRUE(p$Pass)) &&
        all(vapply(seq_along(rr), function(i) isTRUE(cuts[[i]]$yours$length == f$Trimmed_Length[i]) &&
                     (f$Trimmed_Length[i] == 0 || isTRUE(cuts[[i]]$yours$start == f$Trim_Start[i])), TRUE))
    }, TRUE))
  })
  if (!is.na(python) && exists("res") && !is.null(res) && all(nzchar(Sys.which(c("blastn", "blastdbcmd", "makeblastdb"))))) {
    source(file.path(ROOT, "tests", "blast_fixture.R"))
    # a 16S database made of this run's sequences, under accessions the fake NCBI knows
    hx <- paste(readLines(file.path(ROOT, "tests", "fixtures", "blast_example.xml")), collapse = "\n")
    ids <- sub("^<Hit_id>([a-z]+\\|)?([^|<]+)\\|?$", "\\2", regmatches(hx, gregexpr("<Hit_id>[^<]+", hx))[[1]])
    defs <- sub("^<Hit_def>", "", regmatches(hx, gregexpr("<Hit_def>[^<]+", hx))[[1]])
    keep <- !duplicated(ids); ids <- ids[keep]; defs <- defs[keep]
    ok13 <- which(res$pairs$Pass)[seq_len(min(sum(res$pairs$Pass), length(ids)))]
    refs13 <- stats::setNames(gsub("[^ACGT]", "N", res$pairs$Sequence[ok13]), paste(ids[seq_along(ok13)], defs[seq_along(ok13)]))
    fxd13 <- tempfile("tp_blastfx13_"); dir.create(fxd13)
    www13 <- tp_make_blast_fixture(fxd13, refs13)
    fport13 <- 8700 + sample(0:90, 1)
    fsrv13 <- processx::process$new(python, c("-m", "http.server", fport13, "--bind", "127.0.0.1", "--directory", www13))
    Sys.sleep(1.5)
    bhome13 <- tempfile("tp_bhome13_")
    g13 <- processx::run(tp_rscript(), file.path(ROOT, "setup", "get_blast.R"), error_on_status = FALSE,
                         env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep),
                                 TAXAPEAK_TEST_BLAST_FTP = sprintf("http://127.0.0.1:%d", fport13), TAXAPEAK_BLAST_HOME = bhome13))
    invisible(fsrv13$kill())
    lb13 <- tp_blast_run_info(bhome13)
    check("BLAST+ and the 16S database are set up for a run", g13$status == 0 && !is.null(lb13))
    srv4 <- processx::process$new(python, c(file.path(ROOT, "tests", "mock_ncbi_server.py"), "--port", port,
                                           "--fixtures", file.path(ROOT, "tests", "fixtures"), "--waits", "1"))
    Sys.sleep(1.5)
    S4 <- S; S4$output_dir <- tempfile("tp_local_out_"); S4$blast_database <- "core_nt"     # on this computer it is always 16S
    run4 <- tp_run_start(app, S4, list(email = "student@university.edu", key = ""), blast_local = lb13)
    repeat { Sys.sleep(0.5); pr4 <- tp_run_poll(run4); if (pr4$status != "running" || pr4$elapsed > 600) break }
    invisible(srv4$kill())
    check("a run with BLAST on this computer finishes", pr4$status == "done" && pr4$exit == 0)
    tp_run_keep_result(run4)
    res4 <- tp_load_results(E, S4$output_dir, rds = run4$result)
    check("... it searched the 16S database on this computer, and the results and the methods say so", {
      mt <- paste(readLines(file.path(S4$output_dir, paste0(S4$output_prefix, "_Methods.txt"))), collapse = " ")
      grepl("this computer", res4$settings$blast_where) && identical(res4$settings$blast_database, "16S") && isTRUE(res4$settings$type_strains_only) &&
        grepl("with BLAST+ 2.12.0 on this computer", mt, fixed = TRUE) && !grepl("URL API", mt, fixed = TRUE) &&
        any(grepl("^blast_on_this_computer_", list.files(file.path(S4$output_dir, "cache"))))
    })
    check("... and every sample whose sequence is in the database finds it as its top hit", {
      id4 <- res4$identification[match(res$pairs$Sample_Key[ok13], res4$identification$Sample_Key), ]
      top <- sub("\\.[0-9]+$", "", id4$Top_Hit_Accession); own_acc <- sub("\\.[0-9]+$", "", ids[seq_along(ok13)])
      all(top %in% own_acc) && mean(top == own_acc) >= 0.5 && all(id4$Top_Hit_Identity >= 98.5) && sum(id4$Confidence != "None") >= 1
    })
    log5 <- tempfile(fileext = ".log")
    srv5 <- processx::process$new(python, c(file.path(ROOT, "tests", "mock_ncbi_server.py"), "--port", port,
                                           "--fixtures", file.path(ROOT, "tests", "fixtures"), "--waits", "1", "--log", log5))
    Sys.sleep(1.5)
    S5 <- S; S5$output_dir <- tempfile("tp_type_out_"); S5$blast_database <- "core_nt"
    run5 <- tp_run_start(app, S5, list(email = "student@university.edu", key = ""), type_only = TRUE)
    repeat { Sys.sleep(0.5); pr5 <- tp_run_poll(run5); if (pr5$status != "running" || pr5$elapsed > 600) break }
    invisible(srv5$kill())
    check("type strains only (core_nt at NCBI): every search asks NCBI for sequences from type material only", {
      put <- grep("Blast.cgi Put", readLines(log5), value = TRUE)
      pr5$status == "done" && length(put) >= 1 && all(grepl("db=core_nt", put, fixed = TRUE)) &&
        all(grepl('entrez="sequence from type"[filter]', put, fixed = TRUE))
    })
    check("... and the methods text says so", grepl("restricted to sequences from type material",
          paste(readLines(file.path(S5$output_dir, paste0(S5$output_prefix, "_Methods.txt"))), collapse = " "), fixed = TRUE))
  } else cat("  (BLAST+ or Python 3 not found here - the runs with BLAST on this computer and with type strains only are skipped)\n")
} else {
  cat("\n(No --input folder given: the checks with real .ab1 files were skipped.)\n")
}

cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
if (n_fail > 0) quit(save = "no", status = 1)
