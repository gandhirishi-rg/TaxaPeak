# =============================================================================
#  TaxaPeak setup, step 2: R packages.
#  Installs only what is missing (or too old) into TaxaPeak/library/<R version>.
#  The R installation and its own library are not changed.
# =============================================================================
local({
  a <- commandArgs(FALSE)
  f <- gsub("~+~", " ", sub("^--file=", "", a[grep("^--file=", a)]), fixed = TRUE)
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("TP_ROOT", normalizePath(file.path(here, ".."), winslash = "/"), envir = globalenv())
})

if (getRversion() < "4.1.0")
  stop("This R is version ", getRversion(), ". TaxaPeak needs R 4.1 or newer.", call. = FALSE)

lib <- file.path(TP_ROOT, "library", paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor)))
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(lib)) stop("Could not create the folder ", lib, call. = FALSE)
.libPaths(c(lib, .libPaths()))
cat(sprintf("R %s\nPackages for TaxaPeak go into: %s\n\n", getRversion(), lib))

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 900)
if (.Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin")
  options(install.packages.compile.from.source = "never")   # ready-made binaries, no Rtools needed

# package, where it comes from, oldest version that works, what it is for
P <- data.frame(
  Package = c("shiny", "bslib", "DT", "processx", "later", "jsonlite", "openxlsx", "httr", "curl", "xml2", "dplyr", "ggplot2",
              "ape", "phangorn", "openssl",
              "Biostrings", "pwalign", "sangerseqR", "DECIPHER"),
  Source  = c(rep("CRAN", 15), rep("Bioconductor", 4)),
  Min     = c("1.6.0", "0.3.0", "0.20", "3.4.0", "1.0.0", "1.7.0", "4.2.0", "1.4.0", "4.3", "1.3.0", "1.0.0", "3.4.0",
              "5.0", "2.5.0", "1.0",
              "2.60.0", "1.0.0", "1.30.0", "2.20.0"),
  Purpose = c("the app itself", "the look of the app", "tables", "runs the pipeline in the background", "timers",
              "settings files", "the Excel report", "talks to NCBI", "downloads BLAST+ and the 16S database", "reads BLAST results", "counting", "charts",
              "trees: neighbor-joining, drawing", "trees: UPGMA, maximum likelihood", "the random secret, checksums",
              "DNA sequences", "aligns forward + reverse (R 4.4+)", "reads .ab1 files", "lines sequences up for the tree"),
  stringsAsFactors = FALSE)
if (getRversion() < "4.4.0") P <- P[P$Package != "pwalign", ]

have <- function(p, min) {
  requireNamespace(p, quietly = TRUE) &&
    tryCatch(utils::packageVersion(p) >= min, error = function(e) FALSE)
}
status <- function() vapply(seq_len(nrow(P)), function(i) have(P$Package[i], P$Min[i]), TRUE)
show <- function(ok) {
  cat(sprintf("  %-11s %-13s %-9s %-10s %s\n", "Package", "From", "Status", "Version", "Used for"))
  for (i in seq_len(nrow(P)))
    cat(sprintf("  %-11s %-13s %-9s %-10s %s\n", P$Package[i], P$Source[i], if (ok[i]) "ok" else "MISSING",
                tryCatch(as.character(utils::packageVersion(P$Package[i])), error = function(e) "-"), P$Purpose[i]))
}

ok <- status()
show(ok)
cran <- P$Package[!ok & P$Source == "CRAN"]
bioc <- P$Package[!ok & P$Source == "Bioconductor"]
if (!length(cran) && !length(bioc)) {
  cat("\nAll packages are already installed. Nothing to download.\n")
} else {
  cat(sprintf("\n%d package(s) to install: %s\n", length(cran) + length(bioc), paste(c(cran, bioc), collapse = ", ")))
  cat("This needs the internet and can take 5-15 minutes the first time.\n\n")
  if (length(cran)) {
    cat("---- from CRAN:", paste(cran, collapse = ", "), "\n")
    try(utils::install.packages(cran, lib = lib))
  }
  if (length(bioc)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      cat("---- BiocManager (the tool that installs Bioconductor packages)\n")
      try(utils::install.packages("BiocManager", lib = lib))
    }
    cat("---- from Bioconductor:", paste(bioc, collapse = ", "), "\n")
    try(BiocManager::install(bioc, lib = lib, ask = FALSE, update = FALSE))
  }
  ok <- status()
  cat("\nAfter installing:\n")
  show(ok)
}

if (!all(ok)) {
  cat("\nThese packages could not be installed: ", paste(P$Package[!ok], collapse = ", "), "\n",
      "What to try:\n",
      "  1. Read the first error message above - it usually names the problem.\n",
      "  2. No internet, or a university proxy? Connect (or try another network) and run the setup again.\n",
      "  3. A very new or very old R? Install the current R from https://cran.r-project.org and run the setup again.\n", sep = "")
  quit(save = "no", status = 1)
}
cat("\nAll packages are installed.\n")
