# =============================================================================
#  TaxaPeak setup, step 3: does everything work on this computer?
#  Loads every package, loads the pipeline, and runs it on small made-up data
#  (no .ab1 files and no internet are needed for this check).
# =============================================================================
local({
  a <- commandArgs(FALSE)
  f <- gsub("~+~", " ", sub("^--file=", "", a[grep("^--file=", a)]), fixed = TRUE)
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("TP_ROOT", normalizePath(file.path(here, ".."), winslash = "/"), envir = globalenv())
})
lib <- file.path(TP_ROOT, "library", paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor)))
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))

n_bad <- 0
check <- function(what, expr) {
  res <- tryCatch({ isTRUE(expr) }, error = function(e) { attr(e, "msg") <- conditionMessage(e); e })
  if (isTRUE(res)) cat("  ok      ", what, "\n", sep = "")
  else {
    n_bad <<- n_bad + 1
    cat("  FAILED  ", what, if (inherits(res, "error")) paste0("  (", conditionMessage(res), ")"), "\n", sep = "")
  }
  invisible(isTRUE(res))
}

app <- file.path(TP_ROOT, "app")
old <- setwd(app)
source(file.path("code", "engine.R"))
source(file.path("code", "security.R"))
cat("Checking TaxaPeak ", TP_VERSION, " with R ", as.character(getRversion()), "\n", sep = "")

integ <- tp_integrity(TP_ROOT)
if (is.na(integ$ok)) {
  cat("  note     the program files could not be compared with their checksums (", integ$reason, ")\n", sep = "")
} else {
  check(sprintf("the program files are the delivered ones (%d files match their SHA-256 checksums)", integ$n), integ$ok)
  if (!integ$ok) cat("           changed: ", paste(c(integ$changed, integ$missing), collapse = ", "), "\n", sep = "")
}
if (getRversion() < "4.4.0")
  cat("  note     this is R ", as.character(getRversion()), ". R 4.4 or newer is safer when you open result folders made by other people.\n", sep = "")

miss <- tp_missing_packages()
check(sprintf("all %d R packages can be loaded", length(tp_required_packages())), length(miss) == 0)
if (length(miss)) {
  cat("  Missing: ", paste(miss, collapse = ", "), "\n", sep = "")
  quit(save = "no", status = 1)
}

E <- NULL
check("the pipeline (Sanger_Pipeline.R v2.2) loads", { E <- suppressPackageStartupMessages(tp_load_engine(app)); is.function(E$main) })
suppressPackageStartupMessages(library(shiny))
for (f in c("guide.R", "run.R", "pairs.R", "blastlocal.R", "traces.R", "views.R", "tree.R", "ui.R", "server.R")) source(file.path("code", f))
S <- E$SETTINGS

# made-up reads: a 1,400-base gene, a forward read of bases 1-850 and a reverse read of bases 600-1400
set.seed(16)
gene <- paste(sample(c("A", "C", "G", "T"), 1400, replace = TRUE), collapse = "")
noisy <- function(s, q_ends = 8) {                    # good in the middle, poor at both ends
  n <- nchar(s); q <- rep(45L, n); q[1:25] <- q_ends; q[(n - 39):n] <- q_ends
  list(seq = s, qv = q)
}
fwd <- noisy(substr(gene, 1, 850))
rev <- noisy(E$revcomp(substr(gene, 600, 1400)))
tf <- E$quality_trim(fwd$seq, fwd$qv, S$trim_window, S$trim_qv)
tr <- E$quality_trim(rev$seq, rev$qv, S$trim_window, S$trim_qv)
check("quality trimming removes the poor ends", tf$length < 850 && tf$length > 760 && tf$start > 1)
cons <- E$build_consensus(list(trim = tf), list(trim = tr), S)
check("forward and reverse reads are joined into one sequence",
      identical(cons$Method, "Consensus F+R") && isTRUE(cons$Pass) && grepl(cons$Sequence, gene, fixed = TRUE) && cons$Length > 1300)

xml_file <- file.path(TP_ROOT, "tests", "fixtures", "blast_example.xml")
if (file.exists(xml_file)) {
  hits <- NULL
  check("a BLAST result can be read", {
    parsed <- E$parse_blast_xml(paste(readLines(xml_file, warn = FALSE), collapse = "\n"))
    hits <- parsed[[1]]$hits %||% parsed[[1]]
    is.data.frame(hits) && nrow(hits) > 0
  })
}
check("lessons and quizzes are found in the pipeline", {
  L <- tp_lessons(E, S)
  sum(vapply(L, function(l) l$type == "lesson", TRUE)) >= 10 && sum(vapply(L, function(l) l$type == "quiz", TRUE)) >= 3
})
check("the tree packages can be loaded (ape, phangorn, DECIPHER)", length(tp_tree_missing()) == 0)
if (!length(tp_tree_missing())) check("made-up sequences are lined up and give the right tree", {
  mut <- function(s, p) { x <- strsplit(s, "")[[1]]; i <- which(stats::runif(length(x)) < p); x[i] <- sample(c("A", "C", "G", "T"), length(i), TRUE); paste(x, collapse = "") }
  ca <- mut(gene, 0.06); cb <- mut(gene, 0.06)
  sq <- c(A1 = mut(ca, 0.01), A2 = mut(ca, 0.01), A3 = substr(mut(ca, 0.01), 1, 900), B1 = mut(cb, 0.01), B2 = mut(cb, 0.01), B3 = substr(mut(cb, 0.01), 300, 1400))
  rows <- data.frame(Key = names(sq), Label = names(sq), Kind = "sample", Group = "All", Genus = "x", Sequence = unname(sq), stringsAsFactors = FALSE)
  tr <- tp_tree_run(rows, "nj", "K80", boot = 0, min_shared = 300)
  ape::is.monophyletic(ape::unroot(tr$tree), c("A1", "A2", "A3")) || ape::is.monophyletic(ape::unroot(tr$tree), c("B1", "B2", "B3"))
})
check("a second R process can be started (needed for a run)", {
  p <- processx::process$new(tp_rscript(), c("-e", "cat('taxapeak')"), stdout = "|", stderr = "|")
  p$wait(30000)
  identical(p$read_all_output(), "taxapeak")
})
check("a chart can be drawn", {
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp, 600, 400)
  res <- data.frame(Value = c(15, 20, 25), Passed = c(8, 6, 6), Species_Possible = c(2, 5, 4), Errors_per_kb = c(14, 7, 6))
  print(tp_sweep_plot("trim_qv", res, 20))
  grDevices::dev.off()
  file.exists(tmp) && file.size(tmp) > 5000
})
check("an Excel file can be written", {
  tmp <- tempfile(fileext = ".xlsx")
  openxlsx::write.xlsx(data.frame(a = 1:3), tmp)
  file.exists(tmp)
})
check("the app's pages can be built", inherits(shinyApp(tp_ui(E), tp_server), "shiny.appobj"))
check("the Windows icon (Desktop shortcut) is a complete icon file, 16 to 256 pixels", {
  ico <- tp_ico_sizes(file.path(app, "www", "taxapeak.ico"))
  all(c(16, 24, 32, 48, 256) %in% ico)
})
check("the guards hold (other web sites, programs, hostile text, crafted values)", {
  !tp_host_is_local("other-site.invalid:8080") && tp_host_is_local("127.0.0.1:8080") &&
    !tp_origin_is_own("http://other-site.invalid", "127.0.0.1:8080") && tp_origin_is_own("http://127.0.0.1:8080", "127.0.0.1:8080") &&
    !tp_env_value_safe("x\nR_PROFILE_USER=bad") && !tp_valid_key("abc def") &&
    !tp_can_open(file.path(R.home("bin"), "R"), tempdir()) &&
    !grepl("<script", tp_pill_html("<script>x</script>", "\"><script>"), fixed = TRUE)
})
check("the settings folder can be written", {
  Sys.setenv(TAXAPEAK_CONFIG_DIR = tempfile("pbcfg"))
  tp_config_write(list(test = "ok")) && identical(tp_config_read()$test, "ok")
})
setwd(old)

if (n_bad > 0) {
  cat(sprintf("\n%d check(s) FAILED. TaxaPeak may not work correctly on this computer.\n", n_bad))
  quit(save = "no", status = 1)
}
cat("\nAll checks passed. TaxaPeak is ready.\n")
