# =============================================================================
#  SANGER 16S IDENTIFICATION PIPELINE  (v2.2)
#  Authors: Rishi Rajendra Gandhi (first author), Dr. Rakhee Khandeparker (second author)
#  .ab1 files -> quality trimming -> F/R consensus (error correction)
#             -> NCBI BLAST -> careful identification -> Excel, FASTA, charts
#
#  Written as a TEACHING tool: it asks you questions as it runs and (in
#  teaching mode) explains every step, with short quizzes.
#
#  ---------------------------------------------------------------------------
#  HOW TO RUN (RStudio)
#    1. Double-click "Sanger-BLAST-Pipeline.Rproj" (this sets the project folder)
#    2. Open this file (Sanger_Pipeline.R)
#    3. Click the "Source" button (top-right of the editor) or press Ctrl+Shift+S
#       (Do NOT run it line by line with Ctrl+Enter - the questions need Source.)
#    4. Answer the questions in the Console pane.
#
#  HOW TO RUN (command line, no questions asked)
#    Rscript Sanger_Pipeline.R --input "D:/data/Input" --output "D:/data/Output"
#    Other flags: --no-blast  --no-teach  --max-samples 5  --settings file.json
#
#  NCBI API KEY: never paste your key into this file (it would end up on
#  GitHub). The script asks for it and can save it in your personal
#  .Renviron file. See README.md.
#
#  WANT TO EXPERIMENT WITH THE NUMBERS?  Read PLAY_AROUND.md
# =============================================================================


# =============================================================================
# 0. FIRST STEP: ARE ALL R PACKAGES INSTALLED?  (missing ones get installed)
#    This runs the moment you click Source - before anything else.
# =============================================================================

REQUIRED_PACKAGES <- data.frame(
  Package = c("sangerseqR", "Biostrings", "pwalign", "openxlsx", "httr", "xml2",
              "jsonlite", "dplyr", "ggplot2", "rstudioapi"),
  Source  = c("Bioconductor", "Bioconductor", "Bioconductor", "CRAN", "CRAN", "CRAN",
              "CRAN", "CRAN", "CRAN", "CRAN"),
  Purpose = c("reads .ab1 trace files", "DNA sequences, reverse complement",
              "aligns F + R reads (only R 4.4+)", "writes the Excel report",
              "talks to NCBI over the internet", "reads BLAST / taxonomy XML",
              "reads NCBI JSON, saves settings", "counting and tables",
              "pie and bar charts", "folder picker in RStudio"),
  # pwalign only exists for R >= 4.4 (older R keeps these functions in Biostrings)
  Needed  = c(TRUE, TRUE, getRversion() >= "4.4.0", TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
  # optional = nice to have, the pipeline still runs without it
  Optional = c(rep(FALSE, 9), Sys.getenv("RSTUDIO") == "1"),
  stringsAsFactors = FALSE)

pkg_installed <- function(p) vapply(p, requireNamespace, logical(1), quietly = TRUE)
pkg_version   <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "-")

show_package_table <- function(P) {
  cat(sprintf("  %-11s %-13s %-11s %-9s %s\n", "Package", "Source", "Status", "Version", "Used for"))
  cat("  ", strrep("-", 72), "\n", sep = "")
  for (i in seq_len(nrow(P))) {
    status <- if (P$Installed[i]) "OK" else if (P$Needed[i]) "MISSING" else
              if (P$Optional[i]) "optional" else "not needed"
    cat(sprintf("  %-11s %-13s %-11s %-9s %s\n", P$Package[i], P$Source[i], status,
                if (P$Installed[i]) pkg_version(P$Package[i]) else "-", P$Purpose[i]))
  }
}

check_packages <- function() {
  cat("\n", strrep("=", 74), "\n", sep = "")
  cat(" STEP 0  |  Checking that all R packages are installed\n")
  cat(strrep("=", 74), "\n", sep = "")
  if (getRversion() < "4.1.0")
    stop(sprintf("Your R is version %s. This pipeline needs R 4.1 or newer.\n", getRversion()),
         "  Install the latest R from https://cran.r-project.org and run again.", call. = FALSE)
  cat(sprintf("  R version %s   |   packages are installed in: %s\n\n", getRversion(), .libPaths()[1]))

  P <- REQUIRED_PACKAGES
  P$Installed <- pkg_installed(P$Package)
  show_package_table(P)
  todo <- P[!P$Installed & (P$Needed | P$Optional), ]
  if (!nrow(todo)) {
    cat("\n  All packages are installed.\n")
    return(invisible(TRUE))
  }

  cat(sprintf("\n  %d package(s) must be installed: %s\n", nrow(todo), paste(todo$Package, collapse = ", ")))
  cat("  (CRAN = R's main package archive; Bioconductor = the archive for biology packages.)\n")
  cat("  This needs internet and can take 5-15 minutes the first time.\n")
  if (interactive() && !"--yes" %in% commandArgs(trailingOnly = TRUE)) {
    ans <- tolower(trimws(readline("  ? Install them now? (Y/n): ")))
    if (ans %in% c("n", "no"))
      stop("The pipeline cannot run without these packages. Run the script again when you are ready.", call. = FALSE)
  }

  # settings that avoid the most common installation problems
  repos <- getOption("repos")
  if (is.null(repos) || !"CRAN" %in% names(repos) || repos[["CRAN"]] %in% c("@CRAN@", ""))
    options(repos = c(CRAN = "https://cloud.r-project.org"))
  if (.Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin")
    options(install.packages.compile.from.source = "never")   # use ready-made binaries, no Rtools needed

  cran <- todo$Package[todo$Source == "CRAN"]
  bioc <- todo$Package[todo$Source == "Bioconductor"]
  if (length(cran)) {
    cat("\n  Installing from CRAN:", paste(cran, collapse = ", "), "\n")
    try(utils::install.packages(cran))
  }
  if (length(bioc)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      cat("\n  Installing BiocManager (the tool that installs Bioconductor packages)\n")
      try(utils::install.packages("BiocManager"))
    }
    cat("\n  Installing from Bioconductor:", paste(bioc, collapse = ", "), "\n")
    try(BiocManager::install(bioc, ask = FALSE, update = FALSE))
  }

  # check again: did it work?
  P$Installed <- pkg_installed(P$Package)
  cat("\n  After installation:\n")
  show_package_table(P)
  still <- P$Package[!P$Installed & P$Needed]
  if (length(still)) {
    cat("\n  Some packages could not be installed. What to try:\n",
        "   1. Read the red error message above - it usually names the problem.\n",
        "   2. No internet or a university proxy? Connect and run the script again.\n",
        "   3. 'library is not writable'? Let R create a personal library when it asks (answer yes).\n",
        "   4. Bioconductor version problem? Run  BiocManager::valid()  and follow its advice,\n",
        "      or install the newest R from https://cran.r-project.org.\n",
        "   5. Install one package on its own to see the full error, e.g.\n",
        "        BiocManager::install(\"sangerseqR\")\n", sep = "")
    stop("Could not install: ", paste(still, collapse = ", "), call. = FALSE)
  }
  if (any(!P$Installed & P$Optional))
    cat("\n  (Optional package could not be installed - the pipeline still works without it.)\n")
  cat("\n  All required packages are now installed.\n")
  invisible(TRUE)
}

load_packages <- function() {
  suppressPackageStartupMessages({
    library(Biostrings)
    if (requireNamespace("pwalign", quietly = TRUE)) library(pwalign)  # must come after Biostrings
    library(sangerseqR)
    library(openxlsx)
    library(httr)
    library(xml2)
    library(dplyr)
    library(ggplot2)
  })
  cat("  All packages loaded.\n")
}

install_and_load <- function() {
  check_packages()
  load_packages()
}

# >>> THE FIRST THING THAT HAPPENS WHEN YOU CLICK SOURCE <<<
if (!isTRUE(getOption("sanger.skip_package_check"))) install_and_load()


# =============================================================================
# 1. DEFAULT SETTINGS  (beginners: leave these alone - the script asks you)
# =============================================================================

SETTINGS <- list(
  # --- folders -------------------------------------------------------------
  input_dir      = "Input",     # folder with .ab1 files (sub-folders are searched)
  output_dir     = "Output",    # results are written here
  output_prefix  = "Sanger",    # file names start with this, e.g. Sanger_Results.xlsx

  # --- teaching ------------------------------------------------------------
  teach_mode     = TRUE,        # explain each step
  quiz           = TRUE,        # short multiple-choice questions while it runs

  # --- file names, pairing, groups -----------------------------------------
  name_patterns  = c("pcr_style", "direction_first", "number_first", "name_then_primer"),
  custom_pattern = "",          # your own regex with (?<id>...) and (?<dir>...)
  control_pattern = "^(NIL|NTC|NEG|BLANK|H2O|WATER)",  # negative controls
  pair_within    = "folder",    # "folder" = only pair F/R found in the same folder (safe)
                                # "all"    = pair across the whole input folder
  group_level    = 1,           # 1 = first sub-folder of Input is the experimental group
                                # 0 = no groups
  remove_duplicates = TRUE,     # skip byte-identical copies of the same .ab1 file

  # --- quality trimming ----------------------------------------------------
  trim_window    = 20,          # sliding window size (bases)
  trim_qv        = 20,          # minimum average Phred quality in the window

  # --- consensus -----------------------------------------------------------
  min_trimmed_for_pair   = 100, # a read needs this many good bases to be merged
  min_overlap            = 40,  # F and R must overlap by at least this many bases
  min_overlap_identity   = 90,  # ...and agree at >= this % in the overlap
  min_single_read        = 800, # if no merge: best single read must be this long
  min_consensus_for_blast = 800,# final sequence must be this long to BLAST
  max_ambiguous_pct      = 2,   # max % of N / IUPAC codes in the final sequence
                                # (more suggests a mixed template or a bad read)
  prefer_clean_pct       = 1,   # BLAST counts ambiguous bases as mismatches, so a
                                # sequence with >1% of them can never reach the 99%
                                # species threshold. If the merged sequence has more
                                # than this, a clean single read (<= 1%) is used.

  # --- NCBI BLAST ----------------------------------------------------------
  run_blast        = TRUE,
  blast_database   = "16S",     # "16S" (type strains, best for bacteria), "core_nt", "nt"
  exclude_uncultured = TRUE,    # ignore "uncultured"/environmental hits (nt/core_nt)
  blast_evalue     = 1e-20,
  blast_max_hits   = 20,
  blast_batch_size = 10,        # sequences sent per BLAST request
  megablast        = TRUE,      # fast algorithm for highly similar sequences
  blast_submit_delay  = 11,     # seconds between submissions (NCBI asks >= 10)
  blast_poll_interval = 60,     # seconds between status checks (NCBI asks >= 60)
  blast_max_wait      = 1800,   # give up on one request after 30 minutes

  # --- identification thresholds (% identity) ------------------------------
  id_species = 99.0,            # species  (Janda & Abbott 2007; CLSI MM18)
  id_genus   = 97.0,            # genus    (CLSI MM18)
  id_family  = 86.5,            # family   (Yarza et al. 2014 median values)
  id_order   = 82.0,            # order
  id_class   = 78.5,            # class
  id_phylum  = 75.0,            # phylum
  tie_margin = 0.8,             # a species is only named if it beats other species by
                                # >= 0.8 % identity (CLSI MM18 separation rule)
  min_query_cover = 90,         # % of your sequence that must be aligned
                                # (strict CLSI-style workflows use 98)

  # --- charts ----------------------------------------------------------------
  chart_top_n           = 12,   # show the 12 biggest taxa, lump the rest as "Other"
  chart_show_unresolved = TRUE, # show samples not identified to that rank

  # --- chromatogram review PDF -----------------------------------------------
  chromatogram_review = TRUE,   # draw the traces of samples that deserve a look
  chromatogram_max    = 15,     # at most this many samples (3 pages each)
  chromatogram_min_corrections = 10,  # flag samples where F and R disagreed this often

  # --- testing ---------------------------------------------------------------
  max_samples = Inf             # e.g. 5 = only process the first 5 samples
)

TOOL_NAME <- "SangerTeachingPipeline"
RANKS     <- c("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")


# =============================================================================
# 2. SMALL HELPERS: printing, lessons, questions
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

.pipe <- new.env()          # holds run-time state (log file, teaching flags ...)
.pipe$teach <- TRUE
.pipe$quiz  <- TRUE
.pipe$batch <- FALSE
.pipe$log   <- NULL
.pipe$quiz_score <- c(right = 0, asked = 0)

is_asking <- function() interactive() && !isTRUE(.pipe$batch)

say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  if (!is.null(.pipe$log)) cat(msg, "\n", sep = "", file = .pipe$log, append = TRUE)
}

rule <- function(ch = "=", n = 72) strrep(ch, n)

step_header <- function(n, title) {
  say("")
  say(rule())
  say(sprintf(" STEP %s  |  %s", n, title))
  say(rule())
}

pause <- function() {
  if (is_asking() && isTRUE(.pipe$teach)) invisible(readline("  Press [Enter] to continue... "))
}

# Print a boxed lesson. Each argument is one paragraph.
# Paragraphs starting with ">" are printed as-is (code examples).
lesson <- function(title, ...) {
  if (!isTRUE(.pipe$teach)) return(invisible())
  paras <- c(...)
  cat("\n  +--- LESSON: ", title, " ", strrep("-", max(2, 54 - nchar(title))), "\n", sep = "")
  for (i in seq_along(paras)) {
    p <- paras[i]
    if (startsWith(p, ">")) {
      cat("  |    ", sub("^>\\s?", "", p), "\n", sep = "")
    } else {
      cat(paste0("  |  ", strwrap(p, width = 66), collapse = "\n"), "\n", sep = "")
    }
    if (i < length(paras) && !startsWith(paras[min(i + 1, length(paras))], ">")) cat("  |\n")
  }
  cat("  +", strrep("-", 68), "\n", sep = "")
  pause()
}

ask_text <- function(question, default = "") {
  if (!is_asking()) return(default)
  prompt <- sprintf("  ? %s%s: ", question,
                    if (nzchar(default)) sprintf(" [Enter = %s]", default) else "")
  ans <- trimws(readline(prompt))
  ans <- gsub('^["\']|["\']$', "", ans)          # remove pasted quotes
  if (!nzchar(ans)) default else ans
}

ask_yes_no <- function(question, default = TRUE) {
  if (!is_asking()) return(default)
  hint <- if (default) "Y/n" else "y/N"
  repeat {
    ans <- tolower(trimws(readline(sprintf("  ? %s (%s): ", question, hint))))
    if (ans == "") return(default)
    if (ans %in% c("y", "yes")) return(TRUE)
    if (ans %in% c("n", "no"))  return(FALSE)
    cat("    Please type y or n.\n")
  }
}

ask_number <- function(question, default, min = -Inf, max = Inf, whole = FALSE) {
  if (!is_asking()) return(default)
  repeat {
    ans <- trimws(readline(sprintf("  ? %s [Enter = %s]: ", question, format(default))))
    if (ans == "") return(default)
    x <- suppressWarnings(as.numeric(ans))
    if (!is.na(x) && x >= min && x <= max) return(if (whole) round(x) else x)
    cat(sprintf("    Please enter a number between %s and %s.\n", min, max))
  }
}

# Settings that must be whole numbers (window sizes, lengths, counts). A typed
# "20.5" or a value from a JSON file is rounded here, once, so that nothing
# downstream has to worry about it.
WHOLE_NUMBER_SETTINGS <- c("trim_window", "trim_qv", "min_trimmed_for_pair", "min_overlap", "min_single_read",
                           "min_consensus_for_blast", "blast_max_hits", "blast_batch_size", "chart_top_n",
                           "chromatogram_max", "chromatogram_min_corrections", "group_level")
tidy_settings <- function(S) {
  for (k in WHOLE_NUMBER_SETTINGS) if (!is.null(S[[k]]) && is.finite(S[[k]])) S[[k]] <- as.integer(round(S[[k]]))
  if (!is.null(S$max_samples)) {
    S$max_samples <- suppressWarnings(as.numeric(S$max_samples))      # "Inf" from JSON -> Inf
    if (is.na(S$max_samples)) S$max_samples <- Inf
    if (is.finite(S$max_samples)) S$max_samples <- max(1, round(S$max_samples))
  }
  S
}

ask_choice <- function(question, choices, default = 1) {
  if (!is_asking()) return(default)
  cat("  ? ", question, "\n", sep = "")
  for (i in seq_along(choices)) cat(sprintf("      %d. %s%s\n", i, choices[i],
                                            if (i == default) "   <- default" else ""))
  ask_number("Your choice", default, 1, length(choices))
}

quiz <- function(question, options, correct, explanation) {
  if (!is_asking() || !isTRUE(.pipe$teach) || !isTRUE(.pipe$quiz)) return(invisible())
  cat("\n  QUICK QUIZ: ", question, "\n", sep = "")
  for (i in seq_along(options)) cat(sprintf("      %s) %s\n", letters[i], options[i]))
  ans <- tolower(trimws(readline("  Your answer (letter, or Enter to skip): ")))
  if (ans == "") { cat("  Skipped. Answer: ", letters[correct], ") ", options[correct], "\n", sep = ""); return(invisible()) }
  .pipe$quiz_score["asked"] <- .pipe$quiz_score["asked"] + 1
  if (ans == letters[correct]) {
    .pipe$quiz_score["right"] <- .pipe$quiz_score["right"] + 1
    cat("  Correct!  ", sep = "")
  } else {
    cat("  Not quite - the answer is ", letters[correct], ") ", options[correct], ".  ", sep = "")
  }
  cat(paste(strwrap(explanation, 66, exdent = 2), collapse = "\n"), "\n")
}

progress <- function(i, n, label = "") {
  if (n < 2) return(invisible())
  if (i == 1 || i == n || i %% max(1, round(n / 20)) == 0) {
    cat(sprintf("\r    %s %d/%d (%d%%)   ", label, i, n, round(100 * i / n)))
    if (i == n) cat("\n")
  }
}

clean_path <- function(p) {
  p <- gsub("\\\\", "/", trimws(gsub('^["\']|["\']$', "", trimws(p))))
  normalizePath(p, winslash = "/", mustWork = FALSE)
}

md5_string <- function(x) {
  tf <- tempfile(); on.exit(unlink(tf))
  writeLines(x, tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}

pct <- function(a, b) ifelse(b > 0, round(100 * a / b, 1), NA_real_)


# =============================================================================
# 3. PACKAGES
# =============================================================================

# Package checking and loading is done at the very top of this file (section 0),
# so it happens before anything else when you click Source.


# =============================================================================
# 4. FINDING FILES, DUPLICATES, NAMES
# =============================================================================

NAME_PATTERNS <- list(
  pcr_style = list(
    label = "..._PCR_<ID>_<primer ending in F/R>_<well>   e.g. 0326_0727_001_PCR_A2_27F_D07",
    regex = "_PCR_(?<id>[^_]+)_(?<primer>[^_]*?(?<dir>[FR]))(?:_|$)"),
  direction_first = list(
    label = "<F/R><number>...                               e.g. F08, F082025-10-30...",
    regex = "^(?<dir>[FR])(?<id>\\d+?)(?=\\d{4}-\\d{2}-\\d{2}|[_ .-]|$)"),
  number_first = list(
    label = "<number><F/R>...                               e.g. 60F, 1F2025-08-19...",
    regex = "^(?<id>\\d+?)(?<dir>[FR])(?=\\d{4}-\\d{2}-\\d{2}|[_ .-]|$)"),
  name_then_primer = list(
    label = "<name>_<primer ending in F/R>                  e.g. A2_27F, S12-R, Swab3_1492R_C04",
    regex = "^(?<id>[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*?)[_ .-]+(?<primer>[A-Za-z0-9]*?(?<dir>[FR]))(?=[_ .-]|$)")
)

# Apply one regex to many names; returns data.frame(id, dir, primer) with NA where no match
match_names <- function(x, regex) {
  x[is.na(x)] <- ""                     # a file without a stored sample name
  m  <- regexpr(regex, x, perl = TRUE, ignore.case = TRUE)
  st <- attr(m, "capture.start"); ln <- attr(m, "capture.length")
  grab <- function(g) {
    if (!g %in% colnames(st)) return(rep(NA_character_, length(x)))
    out <- substr(x, st[, g], st[, g] + ln[, g] - 1)
    out[m == -1 | ln[, g] <= 0] <- NA_character_
    out
  }
  dir <- grab("dir")
  dir <- toupper(substr(dir, nchar(dir), nchar(dir)))   # last letter: F or R
  data.frame(id = grab("id"), dir = dir, primer = grab("primer"), stringsAsFactors = FALSE)
}

# Order pattern names so the one that fits the most files is tried first
rank_patterns <- function(names_vec, pattern_ids, custom = "") {
  pats <- lapply(pattern_ids, function(p) NAME_PATTERNS[[p]]$regex)
  names(pats) <- pattern_ids
  if (nzchar(custom)) pats <- c(list(custom = custom), pats)
  hits <- vapply(pats, function(rx) sum(!is.na(match_names(names_vec, rx)$id)), numeric(1))
  pats[order(-hits)][hits[order(-hits)] > 0]
}

parse_names <- function(names_vec, patterns) {
  res <- data.frame(id = NA_character_, dir = NA_character_, primer = NA_character_,
                    pattern = NA_character_, stringsAsFactors = FALSE)[rep(1, length(names_vec)), ]
  for (p in names(patterns)) {
    todo <- is.na(res$id)
    if (!any(todo)) break
    m <- match_names(names_vec[todo], patterns[[p]])
    ok <- !is.na(m$id) & m$dir %in% c("F", "R")
    idx <- which(todo)[ok]
    res$id[idx] <- m$id[ok]; res$dir[idx] <- m$dir[ok]
    res$primer[idx] <- m$primer[ok]; res$pattern[idx] <- p
  }
  # "08" and "8" are the same sample
  num <- grepl("^[0-9]+$", res$id)
  res$id[num] <- sub("^0+(?=[0-9])", "", res$id[num], perl = TRUE)
  rownames(res) <- NULL
  res
}

# Read the sample name stored inside an .ab1 file (SMPL tag), cheaply
read_smpl_name <- function(path) {
  tryCatch({
    ab <- suppressWarnings(sangerseqR::read.abif(path))
    s <- ab@data[["SMPL.1"]]
    if (is.raw(s)) s <- rawToChar(s)
    if (is.null(s)) NA_character_ else trimws(as.character(s))
  }, error = function(e) NA_character_)
}

scan_input <- function(S) {
  rel <- list.files(S$input_dir, pattern = "\\.ab1$", recursive = TRUE, ignore.case = TRUE)
  if (!length(rel)) return(NULL)
  full <- file.path(S$input_dir, rel)
  df <- data.frame(File = basename(rel), Rel_Path = rel, Full_Path = full,
                   Folder = dirname(rel), stringsAsFactors = FALSE)
  df$Size_KB <- round(file.size(full) / 1024, 1)
  df$MD5 <- unname(tools::md5sum(full))

  # groups and runs from the folder structure
  parts <- strsplit(df$Folder, "/", fixed = TRUE)
  lvl <- S$group_level
  df$Group <- vapply(parts, function(p) if (lvl >= 1 && length(p) >= lvl && p[1] != ".") p[lvl] else "(top folder)", "")
  if (all(df$Group == "(top folder)")) df$Group <- "All"     # no sub-folders at all: no groups
  df$Run   <- vapply(parts, function(p) if (lvl >= 1 && length(p) > lvl) p[lvl + 1] else
                       if (lvl == 0 && p[1] != ".") p[1] else "", "")

  # duplicates: identical content -> keep the copy with the shortest path
  df$Depth <- lengths(parts)
  df <- df[order(df$MD5, df$Depth, nchar(df$Rel_Path)), ]
  df$Duplicate_Of <- NA_character_
  dup <- duplicated(df$MD5)
  first_of <- df$Rel_Path[match(df$MD5, df$MD5)]
  df$Duplicate_Of[dup] <- first_of[dup]
  df <- df[order(df$Rel_Path), ]
  rownames(df) <- NULL
  df
}


# =============================================================================
# 5. READING .ab1 FILES AND QUALITY TRIMMING
# =============================================================================

read_ab1 <- function(path) {
  out <- list(seq = "", qv = integer(0), smpl = NA_character_, ok = FALSE, error = "")
  ab <- tryCatch(suppressWarnings(sangerseqR::read.abif(path)), error = function(e) e)
  if (inherits(ab, "error")) { out$error <- conditionMessage(ab); return(out) }
  d <- ab@data
  s <- d[["PBAS.2"]] %||% d[["PBAS.1"]] %||% ""
  if (is.raw(s)) s <- rawToChar(s)
  q <- d[["PCON.2"]] %||% d[["PCON.1"]] %||% integer(0)
  if (is.raw(q)) q <- as.integer(q)
  if (is.character(q)) q <- utf8ToInt(paste(q, collapse = ""))
  sm <- d[["SMPL.1"]]
  if (is.raw(sm)) sm <- rawToChar(sm)
  s <- toupper(gsub("[^A-Za-z]", "", s))
  s <- gsub("[^ACGTRYSWKMBDHVN]", "N", s)          # anything odd becomes N
  n <- min(nchar(s), length(q))
  if (nchar(s) == 0) { out$error <- "No base calls in file"; return(out) }
  if (length(q) == 0) { out$error <- "No quality values in file"; out$seq <- s; return(out) }
  out$seq <- substr(s, 1, n); out$qv <- as.integer(q[seq_len(n)])
  out$smpl <- if (is.null(sm)) NA_character_ else trimws(as.character(sm))
  out$ok <- TRUE
  out
}

# Sliding-window trim: keep the region from the first to the last window whose
# mean quality is >= threshold.
quality_trim <- function(seq, qv, window = 20, threshold = 20) {
  empty <- list(seq = "", qv = integer(0), start = NA_integer_, end = NA_integer_, length = 0L)
  n <- min(nchar(seq), length(qv))
  if (n == 0) return(empty)
  seq <- substr(seq, 1, n); qv <- qv[seq_len(n)]
  if (n < window) {
    if (mean(qv) >= threshold) return(list(seq = seq, qv = qv, start = 1L, end = n, length = n))
    return(empty)
  }
  cs <- c(0, cumsum(as.numeric(qv)))
  win_mean <- (cs[(window + 1):(n + 1)] - cs[1:(n - window + 1)]) / window
  good <- which(win_mean >= threshold)
  if (!length(good)) return(empty)
  left <- min(good); right <- max(good) + window - 1
  list(seq = substr(seq, left, right), qv = qv[left:right],
       start = left, end = right, length = right - left + 1L)
}


# =============================================================================
# 6. CONSENSUS: MERGE FORWARD + REVERSE, CORRECT DISAGREEMENTS
# =============================================================================

IUPAC_PAIR <- c(AG = "R", GA = "R", CT = "Y", TC = "Y", GC = "S", CG = "S",
                AT = "W", TA = "W", GT = "K", TG = "K", AC = "M", CA = "M")
is_acgt <- function(b) b %in% c("A", "C", "G", "T")

revcomp <- function(s) as.character(reverseComplement(DNAString(s)))

align_overlap <- function(a, b) {
  sm <- nucleotideSubstitutionMatrix(match = 2, mismatch = -3, baseOnly = FALSE)
  aln <- pairwiseAlignment(DNAString(a), DNAString(b), type = "overlap",
                           substitutionMatrix = sm, gapOpening = 5, gapExtension = 2)
  pa <- strsplit(as.character(alignedPattern(aln)), "")[[1]]
  sa <- strsplit(as.character(alignedSubject(aln)), "")[[1]]
  # identity is measured only where BOTH reads have a clear A/C/G/T call:
  # gaps and IUPAC codes at the noisy read ends should not hide a real overlap
  clear <- is_acgt(pa) & is_acgt(sa)
  list(aln = aln, pa = pa, sa = sa,
       ps = start(pattern(aln)), pe = end(pattern(aln)),
       ss = start(subject(aln)), se = end(subject(aln)),
       overlap = length(pa),
       identity = if (sum(clear) >= 10) round(100 * mean(pa[clear] == sa[clear]), 1) else 0)
}

# f, r: trimmed reads as list(seq, qv). r is in its ORIGINAL orientation.
merge_reads <- function(f, r, S) {
  r_seq <- revcomp(r$seq); r_qv <- rev(r$qv)
  a <- align_overlap(f$seq, r_seq)
  res <- list(merged = FALSE, overlap = a$overlap, identity = a$identity,
              corrected = 0L, ambiguous_made = 0L, indels_resolved = 0L,
              seq = "", qv = numeric(0), note = "")
  if (a$overlap < S$min_overlap || a$identity < S$min_overlap_identity) {
    res$note <- sprintf("F and R do not overlap (best overlap %d bp, %.1f%% identical)",
                        a$overlap, a$identity)
    return(res)
  }
  L  <- length(a$pa)
  pq <- qq <- rep(NA_real_, L)
  pq[a$pa != "-"] <- f$qv[a$ps:a$pe]
  qq[a$sa != "-"] <- r_qv[a$ss:a$se]
  out_b <- character(L); out_q <- numeric(L)
  flank_q <- function(qvec, i) {             # mean quality around column i in the other read
    w <- qvec[max(1, i - 2):min(L, i + 2)]
    w <- w[!is.na(w)]
    if (length(w)) mean(w) else 0
  }
  for (i in seq_len(L)) {
    b1 <- a$pa[i]; b2 <- a$sa[i]; q1 <- pq[i]; q2 <- qq[i]
    if (b1 != "-" && b2 != "-") {
      # agreement: both reads would have to be wrong in the same way, so the
      # error chances multiply -> the quality scores add up (capped at Q60)
      if (b1 == b2) { out_b[i] <- b1; out_q[i] <- min(60, q1 + q2); next }
      # disagreement: trust the higher-quality, unambiguous call; its confidence
      # is reduced by the quality of the read that disagreed
      e1 <- q1 - ifelse(is_acgt(b1), 0, 10); e2 <- q2 - ifelse(is_acgt(b2), 0, 10)
      if (is_acgt(b1) && is_acgt(b2) && abs(e1 - e2) <= 2) {
        out_b[i] <- IUPAC_PAIR[[paste0(b1, b2)]]; out_q[i] <- min(q1, q2)
        res$ambiguous_made <- res$ambiguous_made + 1L
      } else if (e1 >= e2) {
        out_b[i] <- b1; out_q[i] <- max(1, q1 - q2); res$corrected <- res$corrected + 1L
      } else {
        out_b[i] <- b2; out_q[i] <- max(1, q2 - q1); res$corrected <- res$corrected + 1L
      }
    } else {
      # base in one read, gap in the other (an insertion/deletion error)
      if (b1 != "-") { b <- b1; q <- q1; other <- flank_q(qq, i) } else { b <- b2; q <- q2; other <- flank_q(pq, i) }
      res$indels_resolved <- res$indels_resolved + 1L
      if (q >= other) { out_b[i] <- b; out_q[i] <- q } else { out_b[i] <- ""; out_q[i] <- NA }
    }
  }
  keep <- out_b != ""
  mid_seq <- paste(out_b[keep], collapse = ""); mid_q <- out_q[keep]

  # parts covered by only one read
  f_left  <- if (a$ps > 1) list(s = substr(f$seq, 1, a$ps - 1), q = f$qv[1:(a$ps - 1)]) else list(s = "", q = numeric(0))
  r_left  <- if (a$ss > 1) list(s = substr(r_seq, 1, a$ss - 1), q = r_qv[1:(a$ss - 1)]) else list(s = "", q = numeric(0))
  nf <- nchar(f$seq); nr <- nchar(r_seq)
  f_right <- if (a$pe < nf) list(s = substr(f$seq, a$pe + 1, nf), q = f$qv[(a$pe + 1):nf]) else list(s = "", q = numeric(0))
  r_right <- if (a$se < nr) list(s = substr(r_seq, a$se + 1, nr), q = r_qv[(a$se + 1):nr]) else list(s = "", q = numeric(0))
  left  <- if (nchar(f_left$s)  >= nchar(r_left$s))  f_left  else r_left
  right <- if (nchar(r_right$s) >= nchar(f_right$s)) r_right else f_right
  if (nchar(f_left$s) > 10 && nchar(r_left$s) > 10)
    res$note <- "Both reads extend past the overlap on the same side - check the alignment"

  res$merged <- TRUE
  res$seq <- paste0(left$s, mid_seq, right$s)
  res$qv  <- c(left$q, mid_q, right$q)
  res
}

# Build the final sequence for one sample from its F and/or R read
build_consensus <- function(fwd, rev, S) {
  out <- list(Method = "None", Overlap_bp = NA, Overlap_Identity = NA,
              Bases_Corrected = 0L, Ambiguities_Created = 0L, Indels_Resolved = 0L,
              Sequence = "", Length = 0L, Mean_QV = NA, Ambiguous_Bases = 0L,
              Pct_Ambiguous = NA, Expected_Errors = NA, Errors_per_kb = NA,
              Pass = FALSE, Reason = "", Note = "")
  f_ok <- !is.null(fwd) && fwd$trim$length >= S$min_trimmed_for_pair
  r_ok <- !is.null(rev) && rev$trim$length >= S$min_trimmed_for_pair
  notes <- character(0)
  merged_chk <- NULL; m <- NULL

  # Option 1: merge F + R
  if (f_ok && r_ok) {
    m <- merge_reads(fwd$trim, rev$trim, S)
    out$Overlap_bp <- m$overlap; out$Overlap_Identity <- m$identity
    if (nzchar(m$note)) notes <- c(notes, m$note)
    if (m$merged) {
      merged_chk <- check_candidate(m$seq, m$qv, S)
    } else {
      # Diagnostic: does R match F WITHOUT reverse-complementing? -> labels swapped?
      d <- align_overlap(fwd$trim$seq, rev$trim$seq)
      if (d$overlap >= 100 && d$identity >= 90)
        notes <- c(notes, "R matches F without reverse-complementing: check that F/R labels or primers are correct")
    }
  }
  # Option 2: the best single read, written in the forward orientation
  singles <- list()
  if (!is.null(fwd) && fwd$trim$length >= S$min_single_read)
    singles[["Single read (F)"]] <- check_candidate(fwd$trim$seq, fwd$trim$qv, S)
  if (!is.null(rev) && rev$trim$length >= S$min_single_read)
    singles[["Single read (R, reverse-complemented)"]] <- check_candidate(revcomp(rev$trim$seq), rev(rev$trim$qv), S)
  passing <- Filter(function(x) x$Pass, singles)
  longest <- function(lst) names(lst)[which.max(vapply(lst, function(x) x$Length, 0))]

  use <- function(out, method, chk) {
    out$Method <- method
    for (k in names(chk)) out[[k]] <- chk[[k]]
    if (method == "Consensus F+R") {
      out$Bases_Corrected <- m$corrected; out$Ambiguities_Created <- m$ambiguous_made
      out$Indels_Resolved <- m$indels_resolved
    }
    out
  }
  clean <- Filter(function(x) x$Pct_Ambiguous <= S$prefer_clean_pct, passing)
  if (!is.null(merged_chk) && merged_chk$Pass &&
      (merged_chk$Pct_Ambiguous <= S$prefer_clean_pct || !length(clean))) {
    out <- use(out, "Consensus F+R", merged_chk)
  } else if (length(passing)) {
    pick <- if (length(clean)) clean else passing
    out <- use(out, longest(pick), pick[[longest(pick)]])
    if (!is.null(merged_chk))
      notes <- c(notes, sprintf("merged sequence had %.1f%% ambiguous bases; the cleaner single read was used",
                                merged_chk$Pct_Ambiguous))
  } else if (!is.null(merged_chk)) {
    out <- use(out, "Consensus F+R", merged_chk)          # reported, but fails QC
  } else if (length(singles)) {
    out <- use(out, longest(singles), singles[[longest(singles)]])
  } else {
    fl <- if (!is.null(fwd)) fwd$trim$length else 0
    rl <- if (!is.null(rev)) rev$trim$length else 0
    out$Reason <- sprintf("Too short: best trimmed read %d bp < %d bp (single read minimum)",
                          max(fl, rl), S$min_single_read)
    if (is.null(fwd) || is.null(rev)) out$Reason <- paste(out$Reason, "| only one direction available")
  }
  out$Note <- paste(notes, collapse = " | ")
  out
}

# Length and ambiguity of a candidate sequence, checked against the rules
check_candidate <- function(seq, q, S) {
  len <- nchar(seq)
  amb <- nchar(gsub("[ACGT]", "", seq))
  pa  <- if (len) round(100 * amb / len, 2) else NA_real_
  reason <- if (len < S$min_consensus_for_blast) {
    sprintf("Final sequence %d bp < %d bp minimum for BLAST", len, S$min_consensus_for_blast)
  } else if (pa > S$max_ambiguous_pct) {
    sprintf("Too many ambiguous bases (%.1f%% > %s%%)", pa, S$max_ambiguous_pct)
  } else ""
  # Expected number of wrong bases = sum of each base's error probability 10^(-Q/10).
  # These errors are invisible (they look like normal A/C/G/T) but lower the BLAST identity.
  ee <- if (length(q)) sum(10^(-q[!is.na(q)] / 10)) else NA_real_
  list(Sequence = seq, Length = len, Mean_QV = if (length(q)) round(mean(q, na.rm = TRUE), 1) else NA_real_,
       Ambiguous_Bases = amb, Pct_Ambiguous = pa,
       Expected_Errors = round(ee, 2), Errors_per_kb = if (len) round(1000 * ee / len, 2) else NA_real_,
       Pass = reason == "", Reason = reason)
}


# =============================================================================
# 7. NCBI BLAST (URL API) - follows NCBI usage rules
# =============================================================================

BLAST_URL  <- "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EUTILS_URL <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

# NCBI's internal name for the 16S database has changed over the years, so we
# try the candidates in order and remember the first one NCBI accepts.
blast_db_candidates <- function(db) {
  switch(db,
         "16S"     = c("rRNA_typestrains/16S_ribosomal_RNA",
                       "rRNA_typestrains/prokaryotic_16S_ribosomal_RNA"),
         "core_nt" = "core_nt",
         "nt"      = "nt",
         db)                          # any other text is passed to NCBI unchanged
}
.pipe$db_value <- NULL
.pipe$db_confirmed <- FALSE
blast_db_value <- function(db) .pipe$db_value %||% blast_db_candidates(db)[1]

.pipe$last_blast_submit <- Sys.time() - 3600
.pipe$last_eutils <- Sys.time() - 3600

wait_until <- function(last, gap) {
  el <- as.numeric(difftime(Sys.time(), last, units = "secs"))
  if (el < gap) Sys.sleep(gap - el)
}

blast_submit <- function(fasta_text, S) {
  wait_until(.pipe$last_blast_submit, S$blast_submit_delay)
  .pipe$last_blast_submit <- Sys.time()
  body <- list(CMD = "Put", PROGRAM = "blastn", DATABASE = blast_db_value(S$blast_database),
               QUERY = fasta_text, EXPECT = format(S$blast_evalue, scientific = TRUE),
               HITLIST_SIZE = S$blast_max_hits, FORMAT_TYPE = "XML", TOOL = TOOL_NAME)
  if (isTRUE(S$megablast)) body$MEGABLAST <- "on"
  if (nzchar(S$ncbi_email %||% "")) body$EMAIL <- S$ncbi_email
  if (isTRUE(S$exclude_uncultured) && S$blast_database != "16S")
    body$ENTREZ_QUERY <- "all [filter] NOT(environmental samples[organism] OR metagenomes[orgn])"
  resp <- tryCatch(POST(BLAST_URL, body = body, encode = "form", timeout(180)), error = function(e) e)
  if (inherits(resp, "error")) return(list(ok = FALSE, error = conditionMessage(resp)))
  if (status_code(resp) != 200) return(list(ok = FALSE, error = paste("HTTP", status_code(resp))))
  txt  <- content(resp, "text", encoding = "UTF-8")
  rid  <- regmatches(txt, regexec("RID = ([A-Za-z0-9-]+)", txt))[[1]][2]
  rtoe <- suppressWarnings(as.numeric(regmatches(txt, regexec("RTOE = ([0-9]+)", txt))[[1]][2]))
  if (is.na(rid)) return(list(ok = FALSE, error = "NCBI did not return a request ID (RID)"))
  list(ok = TRUE, rid = rid, rtoe = ifelse(is.na(rtoe), 30, rtoe))
}

blast_wait <- function(rid, rtoe, S) {
  t0 <- Sys.time()
  Sys.sleep(min(max(rtoe, 15), S$blast_poll_interval))
  repeat {
    resp <- tryCatch(GET(BLAST_URL, query = list(CMD = "Get", FORMAT_OBJECT = "SearchInfo", RID = rid),
                         timeout(120)), error = function(e) NULL)
    if (!is.null(resp) && status_code(resp) == 200) {
      txt <- content(resp, "text", encoding = "UTF-8")
      st  <- regmatches(txt, regexec("Status=([A-Z]+)", txt))[[1]][2]
      if (!is.na(st)) {
        if (st == "READY") return(if (grepl("ThereAreHits=yes", txt)) "READY" else "NO_HITS")
        if (st %in% c("FAILED", "UNKNOWN")) return(st)
      }
    }
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (el > S$blast_max_wait) return("TIMEOUT")
    cat(sprintf("\r      waiting for NCBI ... %d s   ", round(el)))
    Sys.sleep(S$blast_poll_interval)
  }
}

blast_fetch_xml <- function(rid, S) {
  resp <- tryCatch(GET(BLAST_URL, query = list(CMD = "Get", RID = rid, FORMAT_TYPE = "XML",
                                               HITLIST_SIZE = S$blast_max_hits,
                                               DESCRIPTIONS = S$blast_max_hits,
                                               ALIGNMENTS = S$blast_max_hits),
                       timeout(300)), error = function(e) NULL)
  if (is.null(resp) || status_code(resp) != 200) return(NULL)
  content(resp, "text", encoding = "UTF-8")
}

empty_hits <- function() {
  data.frame(Hit_Rank = integer(0), Accession = character(0), Description = character(0),
             Pct_Identity = numeric(0), Align_Len = numeric(0), Query_Cover = numeric(0),
             E_Value = numeric(0), Bit_Score = numeric(0), stringsAsFactors = FALSE)
}

# Parse BLAST XML -> list of hit tables, one per query, named by query key.
# The key is the name we wrote after ">" in the FASTA (first word of the
# query definition). If NCBI dropped the definition line, 'expected' (the
# names that were submitted, in order) is used to label the queries.
parse_blast_xml <- function(xml_text, expected = NULL) {
  docs <- tryCatch(list(read_xml(xml_text)), error = function(e) NULL)
  if (is.null(docs)) {                                  # several XML documents glued together
    pieces <- strsplit(xml_text, "(?=<\\?xml)", perl = TRUE)[[1]]
    pieces <- pieces[nzchar(trimws(pieces))]
    docs <- lapply(pieces, function(p) tryCatch(read_xml(p), error = function(e) NULL))
    docs <- Filter(Negate(is.null), docs)
  }
  out <- list()
  n_seen <- 0L
  num <- function(node, tag) suppressWarnings(as.numeric(xml_text(xml_find_first(node, tag))))
  for (doc in docs) {
    for (it in xml_find_all(doc, "//Iteration")) {
      n_seen <- n_seen + 1L
      qid  <- xml_text(xml_find_first(it, "Iteration_query-ID"))
      qdef <- trimws(xml_text(xml_find_first(it, "Iteration_query-def")))
      key  <- strsplit(qdef, "\\s+")[[1]][1]
      if (is.na(key) || !nzchar(key) || grepl("^No definition line", qdef)) {
        key <- if (!is.null(expected) && n_seen <= length(expected)) expected[n_seen] else qid
      }
      qlen <- num(it, "Iteration_query-len")
      hits <- xml_find_all(it, "Iteration_hits/Hit")
      if (!length(hits)) { out[[key]] <- empty_hits(); next }
      rows <- lapply(seq_along(hits), function(i) {
        h <- hits[[i]]
        hsps <- xml_find_all(h, "Hit_hsps/Hsp")
        if (!length(hsps)) return(NULL)
        h1 <- hsps[[1]]
        ident <- num(h1, "Hsp_identity"); alen <- num(h1, "Hsp_align-len")
        qf <- vapply(hsps, num, 0, "Hsp_query-from"); qt <- vapply(hsps, num, 0, "Hsp_query-to")
        covered <- length(unique(unlist(Map(function(a, b) seq(min(a, b), max(a, b)), qf, qt))))
        hid <- xml_text(xml_find_first(h, "Hit_id"))
        acc <- regmatches(hid, regexpr("[A-Z]{1,6}_?[0-9]+\\.[0-9]+", hid))
        if (!length(acc)) acc <- xml_text(xml_find_first(h, "Hit_accession"))
        desc <- sub(" >.*$", "", xml_text(xml_find_first(h, "Hit_def")))
        data.frame(Hit_Rank = i, Accession = acc, Description = desc,
                   Pct_Identity = round(100 * ident / alen, 2), Align_Len = alen,
                   Query_Cover = round(100 * covered / qlen, 1),
                   E_Value = num(h1, "Hsp_evalue"), Bit_Score = num(h1, "Hsp_bit-score"),
                   stringsAsFactors = FALSE)
      })
      out[[key]] <- do.call(rbind, rows) %||% empty_hits()
    }
  }
  out
}

# BLAST one batch of sequences. seqs: named character vector (names = keys S0001...)
blast_batch <- function(seqs, S) {
  fasta <- paste0(">", names(seqs), "\n", seqs, collapse = "\n")
  sub <- blast_submit(fasta, S)
  if (!sub$ok) return(list(status = paste("Submit failed:", sub$error), rid = NA, hits = list()))
  say(sprintf("      submitted %d sequence(s), RID %s (NCBI estimate ~%d s)", length(seqs), sub$rid, sub$rtoe))
  st <- blast_wait(sub$rid, sub$rtoe, S)
  cat("\n")
  if (st == "NO_HITS") return(list(status = "No hits", rid = sub$rid,
                                   hits = setNames(rep(list(empty_hits()), length(seqs)), names(seqs))))
  if (st != "READY") return(list(status = paste("BLAST", st), rid = sub$rid, hits = list()))
  xml <- blast_fetch_xml(sub$rid, S)
  if (is.null(xml)) return(list(status = "Could not download results", rid = sub$rid, hits = list()))
  writeLines(xml, file.path(S$cache_dir, paste0("blast_", sub$rid, ".xml")))
  list(status = "Success", rid = sub$rid, hits = parse_blast_xml(xml, expected = names(seqs)))
}

# BLAST all sequences, with a cache so an interrupted run can resume
run_all_blast <- function(seq_tbl, S) {
  dir.create(S$cache_dir, showWarnings = FALSE, recursive = TRUE)
  cache_key <- vapply(seq_tbl$Sequence, function(s)
    md5_string(paste(s, S$blast_database, S$blast_evalue, S$blast_max_hits, S$exclude_uncultured, S$megablast)), "")
  cache_file <- file.path(S$cache_dir, paste0("hits_", cache_key, ".rds"))
  results <- vector("list", nrow(seq_tbl)); names(results) <- seq_tbl$Sample_Key
  for (i in which(file.exists(cache_file))) results[[i]] <- readRDS(cache_file[i])
  todo <- which(!file.exists(cache_file))
  n_cached <- nrow(seq_tbl) - length(todo)
  if (n_cached) say(sprintf("    %d sample(s) already BLASTed in an earlier run - reusing saved results.", n_cached))
  if (!length(todo)) return(results)

  batches <- split(todo, ceiling(seq_along(todo) / S$blast_batch_size))
  say(sprintf("    %d sequence(s) to BLAST in %d request(s). This can take %d-%d minutes.",
              length(todo), length(batches), length(batches) * 1, length(batches) * 6))
  if (length(batches) > 50)
    say("    NCBI asks that runs of more than 50 searches are done at weekends or 9 pm - 5 am US Eastern time.")
  cands <- blast_db_candidates(S$blast_database)
  if (!identical(.pipe$db_confirmed_for, S$blast_database)) {   # a name confirmed earlier in this session stays
    .pipe$db_value <- cands[1]; .pipe$db_confirmed <- FALSE
  }
  # NCBI answers an unknown database name with HTTP 200 but no request ID
  db_name_rejected <- function(st) grepl("did not return a request ID", st, fixed = TRUE)
  for (b in seq_along(batches)) {
    idx <- batches[[b]]
    say(sprintf("    Request %d of %d (%s)", b, length(batches), paste(seq_tbl$Sample_Key[idx], collapse = ", ")))
    seqs <- setNames(seq_tbl$Sequence[idx], seq_tbl$Sample_Key[idx])
    res <- blast_batch(seqs, S)
    ok_status <- c("Success", "No hits")
    # No RID before any success? NCBI may use another name for this database - try the others.
    # (A FAILED search or a network error is not a database-name problem, so no retry here.)
    if (!.pipe$db_confirmed && db_name_rejected(res$status) && length(cands) > 1) {
      for (cand in cands[-1]) {
        .pipe$db_value <- cand
        say("      NCBI did not accept the database name - trying '", cand, "'")
        res <- blast_batch(seqs, S)
        if (!db_name_rejected(res$status)) break
      }
      if (db_name_rejected(res$status)) {
        .pipe$db_value <- cands[1]
        say("      None of the known names for this database were accepted. Check the NCBI BLAST website,")
        say("      choose the 16S database there, and copy its name into blast_database in SETTINGS.")
      }
    }
    if (res$status %in% ok_status && !.pipe$db_confirmed) {
      .pipe$db_confirmed <- TRUE; .pipe$db_confirmed_for <- S$blast_database
      say("      Database accepted by NCBI: ", .pipe$db_value)
    }
    # one sample's result from a batch result; only real results are cached
    store <- function(j, r) {
      h <- r$hits[[seq_tbl$Sample_Key[j]]]
      st <- if (r$status == "Success" && is.null(h)) "Missing from BLAST output" else
            if (r$status == "Success" && nrow(h) == 0) "No hits" else r$status
      results[[j]] <<- list(status = st, rid = r$rid, hits = h %||% empty_hits())
      if (st %in% ok_status) saveRDS(results[[j]], cache_file[j])
    }
    if (!res$status %in% ok_status && length(idx) > 1) {
      say("      Batch failed (", res$status, ") - retrying samples one at a time.")
      for (j in idx) store(j, blast_batch(setNames(seq_tbl$Sequence[j], seq_tbl$Sample_Key[j]), S))
      next
    }
    for (j in idx) store(j, res)
  }
  results
}


# =============================================================================
# 8. TAXONOMY (NCBI E-utilities) AND IDENTIFICATION
# =============================================================================

eutils_call <- function(endpoint, params, S) {
  key <- S$ncbi_api_key %||% ""
  wait_until(.pipe$last_eutils, if (nzchar(key)) 0.11 else 0.35)   # 10/s with key, 3/s without
  params$tool <- TOOL_NAME
  if (nzchar(key)) params$api_key <- key
  if (nzchar(S$ncbi_email %||% "")) params$email <- S$ncbi_email
  for (attempt in 1:4) {
    .pipe$last_eutils <- Sys.time()
    resp <- tryCatch(POST(paste0(EUTILS_URL, endpoint), body = params, encode = "form", timeout(90)),
                     error = function(e) NULL)
    if (!is.null(resp) && status_code(resp) == 200) return(content(resp, "text", encoding = "UTF-8"))
    Sys.sleep(2^attempt)
  }
  NULL
}

# accession -> taxid (batches of 150)
fetch_taxids <- function(accessions, S) {
  accessions <- unique(accessions[!is.na(accessions)])
  out <- data.frame(Accession = character(0), TaxID = character(0), stringsAsFactors = FALSE)
  for (chunk in split(accessions, ceiling(seq_along(accessions) / 150))) {
    txt <- eutils_call("esummary.fcgi", list(db = "nuccore", id = paste(chunk, collapse = ","), retmode = "json"), S)
    if (is.null(txt)) next
    js <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(js$result)) next
    for (uid in unlist(js$result$uids)) {
      e <- js$result[[uid]]
      tid <- as.character(e$taxid %||% NA)
      for (a in unique(c(e$accessionversion, e$caption)))
        if (!is.null(a)) out <- rbind(out, data.frame(Accession = a, TaxID = tid, stringsAsFactors = FALSE))
    }
  }
  out
}

parse_taxonomy_xml <- function(txt) {
  doc <- read_xml(txt)
  taxa <- xml_find_all(doc, "/TaxaSet/Taxon")
  rows <- lapply(taxa, function(tx) {
    name <- xml_text(xml_find_first(tx, "ScientificName"))
    rank <- xml_text(xml_find_first(tx, "Rank"))
    ln   <- xml_find_all(tx, "LineageEx/Taxon")
    lin  <- setNames(c(xml_text(xml_find_all(ln, "ScientificName")), name),
                     c(xml_text(xml_find_all(ln, "Rank")), rank))
    pick <- function(r) { v <- unname(lin[names(lin) %in% r]); if (length(v)) v[length(v)] else NA_character_ }
    ids <- c(xml_text(xml_find_first(tx, "TaxId")), xml_text(xml_find_all(tx, "AkaTaxIds/TaxId")))
    data.frame(TaxID = ids, Scientific_Name = name, Tax_Rank = rank,
               Domain = pick(c("domain", "superkingdom")),   # NCBI renamed superkingdom -> domain
               Kingdom = pick("kingdom"), Phylum = pick("phylum"), Class = pick("class"),
               Order = pick("order"), Family = pick("family"), Genus = pick("genus"),
               Species = pick("species"), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

fetch_lineages <- function(taxids, S) {
  taxids <- unique(taxids[!is.na(taxids) & taxids != "NA"])
  out <- NULL
  for (chunk in split(taxids, ceiling(seq_along(taxids) / 150))) {
    txt <- eutils_call("efetch.fcgi", list(db = "taxonomy", id = paste(chunk, collapse = ","), retmode = "xml"), S)
    if (is.null(txt)) next
    tab <- tryCatch(parse_taxonomy_xml(txt), error = function(e) NULL)
    out <- rbind(out, tab)
  }
  out
}

# When NCBI taxonomy cannot be reached: guess genus/species from the hit description
taxonomy_from_description <- function(desc) {
  d <- sub("^(uncultured|unidentified|unclassified)\\s+", "", desc, ignore.case = TRUE)
  w <- strsplit(d, "\\s+")
  genus <- vapply(w, function(x) if (length(x) && grepl("^[A-Z][a-z]+$", x[1])) x[1] else NA_character_, "")
  sp <- vapply(w, function(x) if (length(x) >= 2 && grepl("^[A-Z][a-z]+$", x[1]) && grepl("^[a-z]+$", x[2]) &&
                                  !x[2] %in% c("bacterium", "sp", "strain", "clone"))
                                paste(x[1], x[2]) else NA_character_, "")
  data.frame(Domain = NA, Kingdom = NA, Phylum = NA, Class = NA, Order = NA, Family = NA,
             Genus = genus, Species = sp, stringsAsFactors = FALSE)
}

add_taxonomy <- function(hits, S) {
  if (!nrow(hits)) return(hits)
  hits$TaxID <- NA_character_
  tid <- fetch_taxids(hits$Accession, S)
  if (nrow(tid)) hits$TaxID <- tid$TaxID[match(hits$Accession, tid$Accession)]
  lin <- if (any(!is.na(hits$TaxID))) fetch_lineages(hits$TaxID, S) else NULL
  if (!is.null(lin) && nrow(lin)) {
    m <- match(hits$TaxID, lin$TaxID)
    for (col in c("Scientific_Name", RANKS)) hits[[col]] <- lin[[col]][m]
    hits$Taxonomy_Source <- ifelse(is.na(m), "BLAST description", "NCBI Taxonomy")
  } else {
    # NCBI Taxonomy not reachable (firewall, bad key, outage): create the rank
    # columns so that the description-based fallback below can fill them
    hits$Scientific_Name <- NA_character_
    for (col in RANKS) hits[[col]] <- NA_character_
    hits$Taxonomy_Source <- "BLAST description"
  }
  miss <- is.na(hits$Genus) & hits$Taxonomy_Source == "BLAST description"
  if (any(miss)) {
    g <- taxonomy_from_description(hits$Description[miss])
    for (col in RANKS) hits[[col]][miss] <- g[[col]]
  }
  hits
}

is_uninformative <- function(hits) {
  for (col in c("Scientific_Name", "Species", "Genus", "Description"))
    if (is.null(hits[[col]])) hits[[col]] <- rep(NA_character_, nrow(hits))
  txt <- paste(hits$Scientific_Name, hits$Species, hits$Description)
  grepl("uncultured|unidentified|metagenome|environmental sample", txt, ignore.case = TRUE) | is.na(hits$Genus)
}

rank_threshold <- function(rank, S) {
  switch(rank, Species = S$id_species, Genus = S$id_genus, Family = S$id_family,
         Order = S$id_order, Class = S$id_class, Phylum = S$id_phylum, 0)
}

# The key "careful identification" logic:
#  a name is reported at a rank only if (1) identity is high enough for that rank
#  and (2) ALL equally-good hits agree at that rank.
identify_sample <- function(hits, S) {
  blank <- setNames(as.list(rep(NA_character_, length(RANKS))), RANKS)
  res <- c(list(Assigned_Name = NA_character_, Assigned_Rank = "Not identified", Confidence = "None",
                Best_Identity = NA_real_, Query_Cover = NA_real_, Competing_Species = "",
                Hits_Considered = 0L, Note = ""), blank)
  if (is.null(hits) || !nrow(hits)) { res$Note <- "No BLAST hits"; return(res) }
  for (col in RANKS) if (is.null(hits[[col]])) hits[[col]] <- rep(NA_character_, nrow(hits))  # defensive
  ok <- hits[hits$E_Value <= S$blast_evalue & hits$Query_Cover >= S$min_query_cover, , drop = FALSE]
  if (!nrow(ok)) { res$Note <- sprintf("No hit with E-value <= %g and query cover >= %s%%", S$blast_evalue, S$min_query_cover); return(res) }
  named <- !is_uninformative(ok)
  pool <- if (any(named)) ok[named, , drop = FALSE] else ok
  notes <- character(0)
  if (any(!named) && any(named) && max(ok$Pct_Identity[!named]) > max(pool$Pct_Identity))
    notes <- c(notes, "Better-scoring 'uncultured/unidentified' hits were ignored")
  top <- max(pool$Pct_Identity)
  ties <- pool[pool$Pct_Identity >= top - S$tie_margin, , drop = FALSE]
  res$Best_Identity <- top
  res$Query_Cover <- max(ties$Query_Cover)
  res$Hits_Considered <- nrow(ties)
  sp_all <- unique(na.omit(ties$Species))
  sp_all <- sp_all[!grepl(" sp\\.| bacterium$|uncultured", sp_all)]
  if (length(sp_all) > 1) res$Competing_Species <- paste(head(sp_all, 6), collapse = " | ")

  for (rank in rev(RANKS)) {
    if (top < rank_threshold(rank, S)) next
    vals <- ties[[rank]]
    if (rank == "Species") vals <- vals[!grepl(" sp\\.| bacterium$|uncultured", vals)]
    vals <- unique(na.omit(vals))
    if (length(vals) == 1) {
      res$Assigned_Rank <- rank; res$Assigned_Name <- vals
      row <- ties[which(ties[[rank]] == vals)[1], ]
      for (r in RANKS[seq_len(match(rank, RANKS))]) res[[r]] <- row[[r]]
      break
    }
  }
  res$Confidence <- switch(res$Assigned_Rank, Species = "High", Genus = "Medium", "Not identified" = "None", "Low")
  if (res$Assigned_Rank == "Genus" && top >= S$id_species && length(sp_all) > 1)
    notes <- c(notes, "16S cannot separate these species - reported at genus level")
  if (res$Assigned_Rank == "Genus" && top < S$id_species)
    notes <- c(notes, sprintf("Identity %.2f%% is below the species threshold (%s%%)", top, S$id_species))
  if (res$Confidence == "Low")
    notes <- c(notes, "Low similarity: possible novel taxon, mixed template or poor sequence - check chromatogram")
  res$Note <- paste(notes, collapse = "; ")
  res
}


# =============================================================================
# 9. CHARTS
# =============================================================================

chart_counts <- function(tab, rank, S, by_group = FALSE) {
  v <- tab[[rank]]
  unresolved <- sprintf("(not identified to %s)", tolower(rank))
  v[is.na(v)] <- unresolved
  df <- data.frame(Taxon = v, Group = if (by_group) tab$Group else "All samples", stringsAsFactors = FALSE)
  if (!S$chart_show_unresolved) df <- df[df$Taxon != unresolved, , drop = FALSE]
  if (!nrow(df)) return(NULL)
  totals <- sort(table(df$Taxon[df$Taxon != unresolved]), decreasing = TRUE)
  keep <- names(totals)[seq_len(min(S$chart_top_n, length(totals)))]
  n_other <- length(totals) - length(keep)
  other_lab <- sprintf("Other (%d taxa)", n_other)
  df$Taxon[!df$Taxon %in% c(keep, unresolved)] <- other_lab
  out <- df %>% count(Group, Taxon, name = "Count") %>%
    group_by(Group) %>% mutate(Percent = round(100 * Count / sum(Count), 1)) %>% ungroup()
  lev <- c(keep, if (n_other > 0) other_lab, if (unresolved %in% out$Taxon) unresolved)
  out$Taxon <- factor(out$Taxon, levels = lev)
  out
}

# Colour-blind-friendly colours (Okabe-Ito, then Tableau 10); grey = Other / not identified
taxon_colors <- function(levels) {
  base <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442",
            unname(grDevices::palette.colors(palette = "Tableau 10"))[-8])
  cols <- rep(base, length.out = length(levels))
  names(cols) <- levels
  cols[grepl("^Other \\(", levels)] <- "#9E9E9E"
  cols[grepl("^\\(not identified", levels)] <- "#DADADA"
  cols
}

pie_chart <- function(cnt, rank, title_extra = "") {
  one_group <- length(unique(cnt$Group)) == 1
  legend_lab <- function(l) {
    if (!one_group) return(l)                        # several pies: counts differ per pie
    n <- cnt$Count[match(l, cnt$Taxon)]
    sprintf("%s  (%d, %.1f%%)", l, n, 100 * n / sum(cnt$Count))
  }
  # y = Percent so that every pie is a full circle, even for small groups
  ggplot(cnt, aes(x = "", y = Percent, fill = Taxon)) +
    geom_col(width = 1, color = "white", linewidth = 0.4) +
    coord_polar("y", start = 0) +
    facet_wrap(~Group, labeller = labeller(Group = function(g)
      sprintf("%s (n = %d)", g, as.integer(tapply(cnt$Count, cnt$Group, sum)[g])))) +
    scale_fill_manual(values = taxon_colors(levels(cnt$Taxon)), labels = legend_lab) +
    theme_void(base_size = 11) +
    labs(title = paste("Taxonomic distribution:", rank, title_extra), fill = rank,
         subtitle = sprintf("%d samples", sum(cnt$Count))) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
          plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
          strip.text = element_text(face = "bold", size = 11),
          legend.text = element_text(size = 9, face = if (rank %in% c("Genus", "Species")) "italic" else "plain"))
}

bar_chart <- function(cnt, rank) {
  ggplot(cnt, aes(x = Group, y = Percent, fill = Taxon)) +
    geom_col(width = 0.7, color = "white", linewidth = 0.3) +
    scale_fill_manual(values = taxon_colors(levels(cnt$Taxon))) +
    scale_y_continuous(expand = c(0, 0), labels = function(x) paste0(x, "%")) +
    labs(title = paste("Group comparison:", rank), x = NULL, y = "Share of samples", fill = rank) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), panel.grid.major.x = element_blank(),
          legend.text = element_text(size = 9, face = if (rank %in% c("Genus", "Species")) "italic" else "plain"))
}

# Open a PDF for writing; if the old file is open in a viewer (Windows locks it),
# write a time-stamped file instead of failing
open_pdf <- function(path, ...) {
  ok <- tryCatch({ pdf(path, ...); TRUE }, error = function(e) FALSE)
  if (!ok) {
    path <- sub("\\.pdf$", format(Sys.time(), "_%H%M%S.pdf"), path)
    say("    (The previous PDF seems to be open in another program - writing ", basename(path), " instead.)")
    pdf(path, ...)
  }
  path
}

make_charts <- function(id_tab, S) {
  files <- character(0)
  if (!nrow(id_tab)) return(files)
  groups <- unique(id_tab$Group)
  pie_pdf <- open_pdf(file.path(S$output_dir, paste0(S$output_prefix, "_Taxonomy_PieCharts.pdf")), width = 11, height = 8)
  on.exit(if (dev.cur() > 1) dev.off(), add = TRUE)
  for (rank in RANKS) {
    cnt <- chart_counts(id_tab, rank, S)
    if (!is.null(cnt)) print(pie_chart(cnt, rank))
    if (length(groups) > 1) {
      cntg <- chart_counts(id_tab, rank, S, by_group = TRUE)
      if (!is.null(cntg)) print(pie_chart(cntg, rank, "(by group)"))
    }
  }
  dev.off(); files <- c(files, pie_pdf)
  if (length(groups) > 1) {
    bar_pdf <- open_pdf(file.path(S$output_dir, paste0(S$output_prefix, "_Group_Comparison.pdf")), width = 11, height = 7)
    for (rank in c("Phylum", "Class", "Order", "Family", "Genus", "Species")) {
      cntg <- chart_counts(id_tab, rank, S, by_group = TRUE)
      if (!is.null(cntg)) print(bar_chart(cntg, rank))
    }
    dev.off(); files <- c(files, bar_pdf)
  }
  files
}

make_qc_pdf <- function(reads, pairs, S) {
  f <- open_pdf(file.path(S$output_dir, paste0(S$output_prefix, "_QC_Report.pdf")), width = 11, height = 7)
  on.exit(if (dev.cur() > 1) dev.off(), add = TRUE)
  rd <- reads[!is.na(reads$Trimmed_Length), ]
  if (nrow(rd)) {
    print(ggplot(rd, aes(x = Trimmed_Length, fill = Direction)) +
            geom_histogram(binwidth = 50, position = "identity", alpha = 0.6, color = "white") +
            geom_vline(xintercept = S$min_single_read, linetype = 2) +
            scale_fill_manual(values = c(F = "#2C7FB8", R = "#D95F0E")) +
            labs(title = "Read length after quality trimming",
                 subtitle = sprintf("Dashed line = single-read minimum (%s bp)", S$min_single_read),
                 x = "Trimmed length (bp)", y = "Number of reads") + theme_minimal(base_size = 12))
    print(ggplot(rd, aes(x = Mean_QV_Raw, y = Trimmed_Length, color = Direction)) +
            geom_point(alpha = 0.6) + scale_color_manual(values = c(F = "#2C7FB8", R = "#D95F0E")) +
            labs(title = "Read quality vs usable length", x = "Mean Phred quality (raw read)",
                 y = "Trimmed length (bp)") + theme_minimal(base_size = 12))
  }
  if (nrow(pairs)) {
    pairs$Outcome <- ifelse(pairs$Pass, pairs$Method, "Failed QC")
    print(ggplot(pairs, aes(x = Group, fill = Outcome)) + geom_bar(width = 0.6) +
            scale_fill_manual(values = c("Consensus F+R" = "#1B9E77", "Single read (F)" = "#7570B3",
                                         "Single read (R, reverse-complemented)" = "#E7298A",
                                         "Failed QC" = "#BDBDBD")) +
            labs(title = "How each sample's final sequence was built", x = NULL, y = "Samples") +
            theme_minimal(base_size = 12))
    ok <- pairs[pairs$Length > 0, ]
    if (nrow(ok)) print(ggplot(ok, aes(x = Length, fill = Method)) +
                          geom_histogram(binwidth = 50, color = "white") +
                          geom_vline(xintercept = S$min_consensus_for_blast, linetype = 2) +
                          labs(title = "Final sequence length", x = "Length (bp)", y = "Samples") +
                          theme_minimal(base_size = 12))
  }
  dev.off()
  f
}

# Run one optional output step; a failure there must never cost the main results
optional_step <- function(what, expr, fallback) {
  tryCatch(expr, error = function(e) {
    say("    ", what, " could not be produced (", conditionMessage(e), ") - continuing without it.")
    while (dev.cur() > 1) dev.off()
    fallback
  })
}

# ---- Chromatogram review: the traces of the samples that deserve a look ------

# Decide which samples to show and why (controls, failed QC, low confidence,
# double peaks, many F/R disagreements), most important first
review_candidates <- function(files, pairs, id_tab, S) {
  out <- list()
  add <- function(key, label, folder, sid, reason, priority)
    out[[length(out) + 1]] <<- data.frame(Sample_Key = key, Sample_Label = label, Folder = folder,
                                          Sample_ID = sid, Reason = reason, Priority = priority,
                                          stringsAsFactors = FALSE)
  ctrl <- files[files$Status == "Negative control" & !is.na(files$Trimmed_Length) & files$Trimmed_Length >= 300, ]
  for (i in seq_len(nrow(ctrl)))
    add(paste0("CTRL", i), ctrl$File[i], ctrl$Folder[i], NA,
        sprintf("NEGATIVE CONTROL gave %d readable bases - possible contamination", ctrl$Trimmed_Length[i]), 1)
  for (i in seq_len(nrow(pairs))) {
    p <- pairs[i, ]
    conf <- if (!is.null(id_tab) && p$Sample_Key %in% id_tab$Sample_Key) id_tab$Confidence[match(p$Sample_Key, id_tab$Sample_Key)] else NA
    note <- if (!is.null(id_tab) && p$Sample_Key %in% id_tab$Sample_Key) id_tab$Note[match(p$Sample_Key, id_tab$Sample_Key)] else ""
    if (!p$Pass) add(p$Sample_Key, p$Sample_Label, p$Folder, p$Sample_ID, paste("FAILED QC:", p$Fail_Reason), 2)
    else if (!is.na(conf) && conf %in% c("None", "Low")) add(p$Sample_Key, p$Sample_Label, p$Folder, p$Sample_ID, paste("LOW CONFIDENCE:", note), 3)
    else if (isTRUE(p$Pct_Ambiguous > S$prefer_clean_pct)) add(p$Sample_Key, p$Sample_Label, p$Folder, p$Sample_ID,
                                                              sprintf("DOUBLE PEAKS: %.1f%% ambiguous bases (mixed template?)", p$Pct_Ambiguous), 4)
    else if (isTRUE(p$Bases_Corrected >= S$chromatogram_min_corrections)) add(p$Sample_Key, p$Sample_Label, p$Folder, p$Sample_ID,
                                                                           sprintf("F and R disagreed at %d positions", p$Bases_Corrected), 5)
  }
  if (!length(out)) return(NULL)
  cand <- do.call(rbind, out)
  cand <- cand[order(cand$Priority), ]
  cand$Shown <- seq_len(nrow(cand)) <= S$chromatogram_max
  cand
}

# Draw one trace with its trimmed ends hatched and a title above it
draw_trace <- function(path, title, trim_start, trim_end, raw_len) {
  ab <- tryCatch(suppressWarnings(sangerseqR::read.abif(path)), error = function(e) NULL)
  sq <- if (!is.null(ab)) tryCatch(suppressWarnings(sangerseqR::sangerseq(ab)), error = function(e) NULL) else NULL
  if (is.null(sq)) { plot.new(); text(0.5, 0.5, paste("Could not read", basename(path))); return(invisible()) }
  t5 <- if (is.na(trim_start)) 0 else trim_start - 1
  t3 <- if (is.na(trim_end) || is.na(raw_len)) 0 else raw_len - trim_end
  op <- par(oma = c(0, 0, 3.2, 0)); on.exit(par(op))
  drawn <- tryCatch({ sangerseqR::chromatogram(sq, width = 120, height = 2, trim5 = max(0, t5), trim3 = max(0, t3),
                                               showcalls = "primary", showtrim = TRUE, cex.base = 0.55, cex.mtext = 0.7); TRUE },
                    error = function(e) { plot.new(); text(0.5, 0.5, paste("Could not draw", basename(path), "-", conditionMessage(e))); FALSE })
  if (!drawn) return(invisible())
  mtext(title, side = 3, outer = TRUE, line = 1.6, font = 2, cex = 0.95)
  mtext("hatched = removed by quality trimming; numbers on the left = base position", side = 3, outer = TRUE,
        line = 0.5, cex = 0.7, col = "grey30")
}

text_page <- function(lines, title = NULL, cex = 0.95) {
  plot.new(); par(mar = c(1, 1, 1, 1))
  y <- 0.97
  if (!is.null(title)) { text(0.02, y, title, adj = c(0, 1), font = 2, cex = 1.4); y <- y - 0.08 }
  for (ln in lines) {
    if (startsWith(ln, "#")) { y <- y - 0.015; text(0.02, y, sub("^#\\s*", "", ln), adj = c(0, 1), font = 2, cex = cex); y <- y - 0.045 }
    else { wrapped <- strwrap(ln, width = 110)
           for (w in wrapped) { text(0.02, y, w, adj = c(0, 1), cex = cex, family = if (startsWith(ln, ">")) "mono" else ""); y <- y - 0.038 } }
  }
}

make_chromatogram_pdf <- function(files, pairs, id_tab, S) {
  cand <- review_candidates(files, pairs, id_tab, S)
  if (is.null(cand)) return(list(file = NULL, table = NULL))
  f <- open_pdf(file.path(S$output_dir, paste0(S$output_prefix, "_Chromatogram_Review.pdf")), width = 11, height = 8.5)
  on.exit(if (dev.cur() > 1) dev.off(), add = TRUE)
  shown <- cand[cand$Shown, ]
  text_page(title = "Chromatogram review - how to read these pages", c(
    sprintf("%d sample(s) deserve a look. %d are shown here (the most important first); all are listed in the Excel sheet 'Review_List'.",
            nrow(cand), nrow(shown)),
    "# What a good trace looks like",
    "Evenly spaced, sharp peaks of similar height, one colour per position, little baseline noise. Quality scores above 20 (the first and last 20-50 bases are always poor - that is normal and is trimmed away).",
    "# Signs of trouble",
    "DOUBLE PEAKS at many positions (two colours under one base): two templates in the tube - a mixed colony, or two PCR products. Fix: re-streak to a single colony and repeat.",
    "PEAKS FADING EARLY (signal lost after 300-500 bases): too little template or poor PCR product. Fix: clean the PCR product, check DNA concentration.",
    "BROAD, UNEVEN OR NOISY PEAKS throughout: dirty template (salts, ethanol, primers). Fix: purify the product, use the sequencing facility's recommended amounts.",
    "ONE READ GOOD, THE OTHER BAD: usually a primer or template-quantity problem in one direction only. Fix: re-sequence that direction; the good read is still used alone when it is long enough.",
    "A NEGATIVE CONTROL WITH A CLEAN TRACE: contamination of reagents or cross-contamination between wells. The whole batch needs scrutiny.",
    "# How the pages are organised",
    "For each sample: a page saying why it was flagged, then the forward trace, then the reverse trace. Hatched areas are the parts removed by quality trimming (window and threshold from your settings). Base calls are printed above the peaks.",
    "# Tip",
    "Zoom to 200-300 % in your PDF viewer to see individual peaks. For an interactive view open the .ab1 file in a free viewer such as UGENE, FinchTV or SnapGene Viewer."))
  for (i in seq_len(nrow(shown))) {
    s <- shown[i, ]
    if (startsWith(s$Sample_Key, "CTRL")) {
      fi <- which(files$File == s$Sample_Label & files$Folder == s$Folder)[1]
      text_page(title = sprintf("%s  -  negative control", s$Sample_Label), c(
        paste("Folder:", s$Folder), paste("Why it is here:", s$Reason),
        "A negative control should contain no DNA. A readable sequence means something got in: check the reagent blank, the water, and neighbouring wells."))
      draw_trace(files$Full_Path[fi], sprintf("Negative control: %s", files$File[fi]), files$Trim_Start[fi], files$Trim_End[fi], files$Raw_Length[fi])
      next
    }
    p <- pairs[pairs$Sample_Key == s$Sample_Key, ][1, ]
    info <- c(paste("Folder:", p$Folder),
              sprintf("Reads: %s   |   forward trimmed %s bp, reverse trimmed %s bp", p$Reads,
                      ifelse(is.na(p$F_Trimmed), "-", p$F_Trimmed), ifelse(is.na(p$R_Trimmed), "-", p$R_Trimmed)),
              sprintf("Final sequence: %s, %d bp, %.1f%% ambiguous, %s disagreements corrected", p$Method, p$Length,
                      ifelse(is.na(p$Pct_Ambiguous), 0, p$Pct_Ambiguous), p$Bases_Corrected),
              "# Why it is here", s$Reason)
    if (nzchar(p$Note)) info <- c(info, "# Note from the pipeline", p$Note)
    if (!is.null(id_tab) && s$Sample_Key %in% id_tab$Sample_Key) {
      r <- id_tab[id_tab$Sample_Key == s$Sample_Key, ]
      info <- c(info, "# BLAST result", sprintf("%s (%s, confidence %s), best identity %s%%, top hit: %s",
                                                ifelse(is.na(r$Assigned_Name), "not identified", r$Assigned_Name), r$Assigned_Rank,
                                                r$Confidence, ifelse(is.na(r$Best_Identity), "-", r$Best_Identity),
                                                ifelse(is.na(r$Top_Hit_Description), "-", r$Top_Hit_Description)))
    }
    info <- c(info, "# What to look for", switch(as.character(s$Priority),
      "2" = "Where does the trace become unreadable? If the peaks fade early, the template was too weak; if they are messy from the start, the template was dirty or mixed.",
      "3" = "Are the peaks clean? If yes, the organism may simply be poorly represented in the database (possible novel taxon). If there are double peaks, the sequence is a mixture and the BLAST result is meaningless.",
      "4" = "Look for positions with two overlapping peaks of similar height. Scattered doubles at the noisy ends are harmless; doubles throughout the read mean two templates.",
      "5" = "Compare the forward and reverse traces at the same region. The read with the smaller, broader peaks is usually the one that was wrong; the pipeline kept the higher-quality base at each disagreement."))
    text_page(title = sprintf("%s  -  %s", s$Sample_Key, s$Sample_Label), info)
    for (d in c("F", "R")) {
      fp <- if (d == "F") p$Forward_Path else p$Reverse_Path
      if (is.null(fp) || !nzchar(fp)) next
      fi <- match(fp, files$Full_Path)
      if (is.na(fi)) { text_page(c(paste("Trace file not found:", fp))); next }
      draw_trace(fp, sprintf("%s  -  %s read: %s", s$Sample_Key, ifelse(d == "F", "forward", "reverse"), files$File[fi]),
                 files$Trim_Start[fi], files$Trim_End[fi], files$Raw_Length[fi])
    }
  }
  list(file = f, table = cand[, c("Sample_Key", "Sample_Label", "Folder", "Reason", "Shown")])
}


# =============================================================================
# 10. EXCEL REPORT
# =============================================================================

write_excel <- function(sheets, S) {
  f <- file.path(S$output_dir, paste0(S$output_prefix, "_Results.xlsx"))
  wb <- createWorkbook()
  hdr <- createStyle(fontColour = "#FFFFFF", fgFill = "#1F4E79", textDecoration = "bold",
                     halign = "center", valign = "center", wrapText = TRUE)
  for (nm in names(sheets)) {
    d <- sheets[[nm]]
    addWorksheet(wb, nm)
    if (is.null(d) || !nrow(d)) { writeData(wb, nm, data.frame(Note = "No data")); next }
    writeData(wb, nm, d, headerStyle = hdr)
    freezePane(wb, nm, firstRow = TRUE)
    w <- pmin(60, pmax(10, nchar(names(d)) + 2,
                       vapply(d, function(x) max(nchar(as.character(head(x, 200))), 0, na.rm = TRUE), 0) + 2))
    if ("Sequence" %in% names(d)) w[names(d) == "Sequence"] <- 40
    setColWidths(wb, nm, cols = seq_along(d), widths = w)
    if ("Confidence" %in% names(d)) {
      col <- which(names(d) == "Confidence")
      for (lv in list(c("High", "#C6EFCE"), c("Medium", "#FFEB9C"), c("Low", "#F8CBAD"), c("None", "#E7E6E6"))) {
        rows <- which(d$Confidence == lv[1]) + 1
        if (length(rows)) addStyle(wb, nm, createStyle(fgFill = lv[2]), rows = rows, cols = col)
      }
    }
  }
  ok <- tryCatch({ saveWorkbook(wb, f, overwrite = TRUE); TRUE }, error = function(e) FALSE)
  if (!ok) {   # the old file is open in Excel (Windows locks it)
    f <- sub("\\.xlsx$", format(Sys.time(), "_%H%M%S.xlsx"), f)
    saveWorkbook(wb, f, overwrite = TRUE)
    say("    (The previous results file is open in Excel - written to ", basename(f), " instead. Close it next time.)")
  }
  f
}

readme_sheet <- function(S) {
  data.frame(
    Item = c("Identification", "Review_List", "Pair_QC", "Read_QC", "BLAST_Hits", "Taxa_Counts", "Sequences",
             "Skipped_Files", "Settings", "",
             "Assigned_Rank", "Confidence", "Competing_Species", "Bases_Corrected",
             "Ambiguities_Created", "Indels_Resolved", "Query_Cover", "Errors_per_kb", ""),
    Explanation = c(
      "One row per sample: final, carefully assigned name (start here).",
      "Samples whose chromatograms deserve a look, and why (drawn in the Chromatogram_Review PDF).",
      "How each sample's F and R reads were combined, and why a sample failed.",
      "One row per .ab1 file: raw length, quality, trimmed length.",
      "All BLAST hits per sample with their NCBI taxonomy.",
      "How many samples per taxon at each rank, overall and per group.",
      "Final sequences (also in the FASTA file).",
      "Files not used: duplicates, unrecognised names, negative controls.",
      "Settings used for this run (for your methods section).",
      "",
      sprintf("Lowest rank that is safe to report: Species needs >= %s%% identity, Genus >= %s%%, Family >= %s%%; all equally good hits must agree.",
              S$id_species, S$id_genus, S$id_family),
      "High = species, Medium = genus, Low = family or above, None = not identified.",
      "Different species that matched equally well (16S cannot separate them).",
      "Positions where F and R disagreed and the higher-quality base was kept.",
      "Positions where F and R disagreed with equal quality (IUPAC code written, e.g. R = A/G).",
      "Insertion/deletion differences between F and R that were resolved by quality.",
      "Percent of your sequence covered by the BLAST alignment.",
      "Expected hidden base-calling errors per 1,000 bp, from the quality scores (10 per kb = 1% lower identity).",
      paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M"), "by Sanger_Pipeline.R v2.2 (Rishi Rajendra Gandhi and Dr. Rakhee Khandeparker)")),
    stringsAsFactors = FALSE)
}


# =============================================================================
# 11. INTERACTIVE SETUP
# =============================================================================

parse_cli <- function(S) {
  a <- commandArgs(trailingOnly = TRUE)
  val <- function(flag) { i <- match(flag, a); if (!is.na(i) && i < length(a)) a[i + 1] else NULL }
  if (!is.null(val("--settings"))) {
    js <- jsonlite::fromJSON(val("--settings"))
    for (k in intersect(names(js), names(S))) S[[k]] <- js[[k]]
  }
  if (!is.null(val("--input")))  S$input_dir  <- val("--input")
  if (!is.null(val("--output"))) S$output_dir <- val("--output")
  if (!is.null(val("--max-samples"))) S$max_samples <- as.numeric(val("--max-samples"))
  if ("--no-blast" %in% a) S$run_blast <- FALSE
  if ("--yes" %in% a || !interactive()) .pipe$batch <- TRUE
  # lessons only make sense when someone is reading along
  if ("--no-teach" %in% a || (.pipe$batch && !"--teach" %in% a)) S$teach_mode <- FALSE
  tidy_settings(S)
}

project_dir <- function() {
  p <- tryCatch(if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    dirname(rstudioapi::getSourceEditorContext()$path) else "", error = function(e) "")
  if (nzchar(p) && dir.exists(p)) p else getwd()
}

choose_folder <- function(question, default) {
  repeat {
    ans <- ask_text(paste0(question, " (type a path, or 'browse')"), default)
    if (tolower(ans) == "browse") {
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
        ans <- rstudioapi::selectDirectory(caption = question) %||% default
      } else if (.Platform$OS.type == "windows") {
        ans <- utils::choose.dir(caption = question) %||% default
      } else { cat("    Folder picker not available here - please type the path.\n"); next }
      if (is.na(ans)) ans <- default
    }
    return(clean_path(ans))
  }
}

setup_ncbi <- function(S) {
  S$ncbi_api_key <- Sys.getenv("NCBI_API_KEY", "")
  S$ncbi_email   <- Sys.getenv("NCBI_EMAIL", "")
  if (nzchar(S$ncbi_api_key)) say("  NCBI API key found in your environment (NCBI_API_KEY).")
  if (!is_asking()) return(S)
  lesson("NCBI API key and e-mail",
         "NCBI lets scripts use its servers for free, but asks them to identify themselves. The API key is used for the taxonomy look-ups (E-utilities) and raises your limit from 3 to 10 requests per second. BLAST itself does not use the key, but NCBI asks for your e-mail so they can contact you if your script causes problems.",
         "Get a key: ncbi.nlm.nih.gov -> Log in -> click your name -> Account Settings -> API Key Management -> Create an API Key.",
         "Never paste the key into a script you put on GitHub. This script can store it in your personal .Renviron file instead, which stays on your computer.")
  if (!nzchar(S$ncbi_api_key)) {
    k <- ask_text("Paste your NCBI API key (or press Enter to continue without one)", "")
    if (nzchar(k)) {
      S$ncbi_api_key <- k
      if (ask_yes_no("Save it in your personal .Renviron so you are not asked again?", TRUE)) {
        env_file <- path.expand("~/.Renviron")
        cat(sprintf('\nNCBI_API_KEY="%s"\n', k), file = env_file, append = TRUE)
        Sys.setenv(NCBI_API_KEY = k)
        say("    Saved to ", env_file, " (restart R later and it is loaded automatically).")
      }
    }
  }
  if (!nzchar(S$ncbi_email)) {
    e <- ask_text("Your e-mail for NCBI (recommended; Enter to skip)", "")
    if (nzchar(e)) {
      S$ncbi_email <- e
      if (ask_yes_no("Save the e-mail in .Renviron too?", TRUE)) {
        cat(sprintf('\nNCBI_EMAIL="%s"\n', e), file = path.expand("~/.Renviron"), append = TRUE)
        Sys.setenv(NCBI_EMAIL = e)
      }
    }
  }
  S
}

save_settings <- function(S) {
  keep <- S[setdiff(names(S), c("ncbi_api_key", "ncbi_email", "cache_dir"))]
  keep$max_samples <- if (is.finite(keep$max_samples)) keep$max_samples else "Inf"
  jsonlite::write_json(keep, file.path(S$output_dir, "pipeline_settings.json"), auto_unbox = TRUE, pretty = TRUE)
}

settings_table <- function(S) {
  keep <- S[setdiff(names(S), c("ncbi_api_key", "cache_dir"))]
  data.frame(Setting = names(keep),
             Value = vapply(keep, function(x) paste(format(x), collapse = ", "), ""),
             stringsAsFactors = FALSE)
}

# A methods paragraph written from the settings and this run's actual numbers,
# ready to paste into a report (and to edit - it is a starting point, not a verdict)
write_methods <- function(files, pairs, id_tab, S) {
  pk <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) "?")
  n_files <- nrow(files); n_dup <- sum(files$Status == "Skipped: duplicate copy")
  n_used <- sum(files$Status == "Used"); n_samples <- nrow(pairs); n_pass <- sum(pairs$Pass)
  n_merged <- sum(pairs$Pass & pairs$Method == "Consensus F+R")
  n_single <- n_pass - n_merged
  med_len <- if (n_pass) round(median(pairs$Length[pairs$Pass])) else NA
  db_name <- switch(S$blast_database, "16S" = "the NCBI 16S ribosomal RNA (Bacteria and Archaea type strains) database",
                    "core_nt" = "the NCBI core nucleotide (core_nt) database", "nt" = "the NCBI nucleotide (nt) database",
                    paste("the NCBI", S$blast_database, "database"))
  methods <- c(
    "METHODS (generated automatically - check and edit before use)", "",
    sprintf(paste(
      "Sanger trace files (n = %d .ab1 files%s) were processed in R %s with the Sanger 16S Identification Pipeline v2.2",
      "(Sanger_Pipeline.R; packages sangerseqR %s, Biostrings %s). Base calls and per-base Phred quality values were read",
      "from each file. Reads were trimmed with a sliding window of %d bases, keeping the region from the first to the last",
      "window with a mean quality of at least Q%d. Forward and reverse reads of the same sample were paired by file name",
      "within each run folder. The reverse read was reverse-complemented and aligned to the forward read (overlap",
      "alignment; minimum overlap %d bp, minimum identity %d%% over unambiguous positions); within the overlap, disagreements",
      "were resolved in favour of the base with the higher quality value, and an IUPAC ambiguity code was written where",
      "qualities were equal. Where reads could not be merged, the longer trimmed read was used if it was at least %d bp.",
      "Final sequences were required to be at least %d bp with at most %s%% ambiguous bases%s."),
      n_files, if (n_dup) sprintf(", of which %d were byte-identical duplicates and excluded", n_dup) else "",
      paste(R.version$major, R.version$minor, sep = "."), pk("sangerseqR"), pk("Biostrings"),
      S$trim_window, S$trim_qv,
      S$min_overlap, S$min_overlap_identity, S$min_single_read, S$min_consensus_for_blast, S$max_ambiguous_pct,
      if (S$prefer_clean_pct < S$max_ambiguous_pct)
        sprintf("; when a merged sequence contained more than %s%% ambiguous bases, a clean single read was preferred", S$prefer_clean_pct) else ""),
    "",
    if (isTRUE(S$run_blast) && !is.null(id_tab)) sprintf(paste(
      "Sequences were compared with %s using %s through the NCBI BLAST URL API (E-value threshold %s, up to %d hits",
      "per query%s). Taxonomic lineages of the hits were retrieved from the NCBI Taxonomy database through E-utilities.",
      "Hits annotated as uncultured or unidentified organisms were disregarded. Identifications were assigned at the",
      "lowest rank supported by the evidence: species at >= %s%% identity provided that the best-matching species exceeded",
      "all other species by at least %s%% (CLSI MM18; Janda and Abbott, 2007), genus at >= %s%%, and family, order, class",
      "and phylum at >= %s, %s, %s and %s%% respectively (Yarza et al., 2014), with a minimum query coverage of %s%%.",
      "Where several species matched within %s%% of each other, the isolate was reported at genus level."),
      db_name, if (isTRUE(S$megablast)) "megaBLAST" else "BLASTN", format(S$blast_evalue), S$blast_max_hits,
      if (isTRUE(S$exclude_uncultured) && S$blast_database != "16S") ", excluding environmental samples and metagenomes" else "",
      S$id_species, S$tie_margin, S$id_genus, S$id_family, S$id_order, S$id_class, S$id_phylum, S$min_query_cover, S$tie_margin)
    else "BLAST was not run in this session.",
    "", "RESULTS SUMMARY (numbers for your text)", "",
    sprintf("%d of %d samples (%d%%) yielded a sequence that passed quality control (%d merged forward+reverse consensus sequences, %d single reads; median length %s bp).",
            n_pass, n_samples, if (n_samples) round(100 * n_pass / n_samples) else 0, n_merged, n_single, ifelse(is.na(med_len), "-", med_len)))
  if (!is.null(id_tab) && nrow(id_tab)) {
    conf <- table(factor(id_tab$Confidence, levels = c("High", "Medium", "Low", "None")))
    methods <- c(methods, sprintf("Of the %d sequences analysed by BLAST, %d were identified to species level, %d to genus level, %d only to a higher rank and %d could not be identified.",
                                  nrow(id_tab), conf[["High"]], conf[["Medium"]], conf[["Low"]], conf[["None"]]))
    gen <- sort(table(id_tab$Genus[!is.na(id_tab$Genus)]), decreasing = TRUE)
    if (length(gen)) methods <- c(methods, sprintf("The most frequent genera were %s.",
      paste(sprintf("%s (n = %d)", names(gen)[seq_len(min(5, length(gen)))], gen[seq_len(min(5, length(gen)))]), collapse = ", ")))
  }
  methods <- c(methods, "", "REFERENCES", "",
    "Janda JM, Abbott SL (2007). 16S rRNA gene sequencing for bacterial identification in the diagnostic laboratory: pluses, perils, and pitfalls. J Clin Microbiol 45:2761-2764.",
    "Clinical and Laboratory Standards Institute (2018). MM18: Interpretive Criteria for Identification of Bacteria and Fungi by Targeted DNA Sequencing, 2nd ed.",
    "Yarza P, et al. (2014). Uniting the classification of cultured and uncultured bacteria and archaea using 16S rRNA gene sequences. Nat Rev Microbiol 12:635-645.",
    "Hill JT, et al. (2014). Poly peak parser: method and software for identification of unknown indels using Sanger sequencing of PCR products. Dev Dyn 243:1632-1636. (sangerseqR)",
    "Camacho C, et al. (2009). BLAST+: architecture and applications. BMC Bioinformatics 10:421.",
    "", sprintf("Generated %s by Sanger_Pipeline.R v2.2. Full settings: pipeline_settings.json / Excel sheet 'Settings'.", format(Sys.time(), "%Y-%m-%d %H:%M")))
  f <- file.path(S$output_dir, paste0(S$output_prefix, "_Methods.txt"))
  writeLines(unlist(lapply(methods, function(m) if (nzchar(m)) strwrap(m, width = 100) else "")), f)
  f
}


# =============================================================================
# 12. THE PIPELINE
# =============================================================================

main <- function() {
  S <- parse_cli(SETTINGS)
  t_start <- Sys.time()

  cat("\n", rule(), "\n", sep = "")
  cat("  SANGER 16S IDENTIFICATION PIPELINE  v2.2\n")
  cat("  by Rishi Rajendra Gandhi and Dr. Rakhee Khandeparker\n")
  cat("  .ab1 -> trim -> consensus -> BLAST -> identification -> report\n")
  cat(rule(), "\n", sep = "")
  if (!is_asking()) cat("  Running without questions (batch mode).\n")

  S$teach_mode <- ask_yes_no("Turn on TEACHING MODE (explains each step, with short quizzes)?", S$teach_mode)
  .pipe$teach <- S$teach_mode
  .pipe$quiz  <- S$quiz && S$teach_mode

  lesson("What this pipeline does",
         "Sanger sequencing reads one DNA fragment of up to ~1000 bases. To identify bacteria we usually sequence the 16S rRNA gene (~1500 bp) from both ends: a forward read (primer e.g. 27F) and a reverse read (primer e.g. 1492R).",
         "The pipeline: (1) finds your .ab1 files and removes duplicate copies, (2) works out the sample and direction of each file, (3) trims the low-quality ends, (4) merges F + R into one longer, error-corrected sequence, (5) compares it with NCBI databases using BLAST, (6) decides how precisely each sample can be named, and (7) writes an Excel report, a FASTA file and charts.")

  # (STEP 0 - the package check - already ran at the top of the file)

  # ---------------------------------------------------------------- STEP 1
  step_header(1, "Finding your .ab1 files")
  pdir <- project_dir()
  def_in  <- if (dir.exists(S$input_dir)) clean_path(S$input_dir) else clean_path(file.path(pdir, S$input_dir))
  S$input_dir <- choose_folder("Folder that contains your .ab1 files", def_in)
  while (!dir.exists(S$input_dir)) {
    if (!is_asking()) stop("Input folder not found: ", S$input_dir)
    say("    That folder does not exist. On Windows you can copy the path from File Explorer's address bar.")
    S$input_dir <- choose_folder("Folder that contains your .ab1 files", def_in)
  }
  def_out <- if (grepl("^(/|[A-Za-z]:)", S$output_dir)) S$output_dir else
               file.path(dirname(S$input_dir), S$output_dir)
  S$output_dir <- choose_folder("Folder for the results", clean_path(def_out))
  dir.create(S$output_dir, showWarnings = FALSE, recursive = TRUE)
  S$cache_dir <- file.path(S$output_dir, "cache")
  .pipe$log <- file.path(S$output_dir, paste0(S$output_prefix, "_log.txt"))
  cat("Run started ", format(Sys.time()), "\n", file = .pipe$log)

  old_settings <- file.path(S$output_dir, "pipeline_settings.json")
  if (file.exists(old_settings) && is_asking() &&
      ask_yes_no("Settings from an earlier run were found in the output folder. Reuse them?", FALSE)) {
    js <- jsonlite::fromJSON(old_settings)
    for (k in setdiff(intersect(names(js), names(S)), c("input_dir", "output_dir"))) S[[k]] <- js[[k]]
    S <- tidy_settings(S)
  }

  say("    Scanning ", S$input_dir, " (including sub-folders) ...")
  files <- scan_input(S)
  if (is.null(files)) stop("No .ab1 files found in ", S$input_dir)
  n_dup <- sum(!is.na(files$Duplicate_Of))
  say(sprintf("    Found %d .ab1 files in %d folders.", nrow(files), length(unique(files$Folder))))

  lesson("What is inside an .ab1 file?",
         "An .ab1 (ABIF) file is written by the sequencer. It holds four fluorescence curves (one per base A, C, G, T), the base calls, a quality score for every base, and the sample name typed on the instrument.",
         "Copying folders around often creates duplicate files. A duplicate counted twice would double a species in your charts. We therefore compute an MD5 'fingerprint' of every file: identical files have identical fingerprints, whatever their names.",
         "> tools::md5sum(\"my_file.ab1\")   # try it yourself")
  if (n_dup > 0) {
    say(sprintf("    %d file(s) are exact copies of another file (same MD5 fingerprint).", n_dup))
    ex <- files[!is.na(files$Duplicate_Of), ][1, ]
    say("      Example: ", ex$Rel_Path)
    say("      is a copy of: ", ex$Duplicate_Of)
    S$remove_duplicates <- ask_yes_no("Skip the duplicate copies (recommended)?", S$remove_duplicates)
  }
  use <- if (S$remove_duplicates) is.na(files$Duplicate_Of) else rep(TRUE, nrow(files))

  # ---------------------------------------------------------------- STEP 2
  step_header(2, "Working out sample IDs and read direction (F / R)")
  lesson("Pairing forward and reverse reads",
         "To merge reads, the pipeline must know which sample each file belongs to and whether it is the forward (F) or reverse (R) read. It reads this from the file name; if the file name is not recognised it tries the sample name stored inside the .ab1 file.",
         "Name patterns are written as 'regular expressions'. Example: ^(?<dir>[FR])(?<id>\\d+) means 'starts with F or R (the direction) followed by digits (the sample ID)'. So F08 -> sample 8, forward.",
         "The same sample number is often re-used in different runs. Reads are therefore only paired when they sit in the same folder.")

  files$Name <- tools::file_path_sans_ext(files$File)
  files$Is_Control <- grepl(S$control_pattern, files$Name, ignore.case = TRUE)
  cand <- use & !files$Is_Control
  pats <- rank_patterns(files$Name[cand], S$name_patterns, S$custom_pattern)
  parsed <- parse_names(files$Name, pats)
  # fall back to the SMPL name inside the file for anything not recognised
  miss <- which(cand & is.na(parsed$id))
  if (length(miss)) {
    sm <- vapply(files$Full_Path[miss], read_smpl_name, "")
    pats_sm <- rank_patterns(sm[!is.na(sm)], S$name_patterns, S$custom_pattern)
    p2 <- parse_names(sm, if (length(pats_sm)) pats_sm else pats)
    ok2 <- !is.na(p2$id)
    parsed[miss[ok2], ] <- p2[ok2, ]
    parsed$pattern[miss[ok2]] <- paste0(p2$pattern[ok2], " (name inside .ab1)")
  }
  files <- cbind(files, Sample_ID = parsed$id, Direction = parsed$dir, Primer = parsed$primer,
                 Name_Pattern = parsed$pattern)

  show_examples <- function() {
    ex <- files[cand, ]
    ex <- ex[c(head(which(!is.na(ex$Sample_ID)), 4), head(which(is.na(ex$Sample_ID)), 2)), ]
    say("    Examples of what was understood:")
    for (i in seq_len(nrow(ex)))
      say(sprintf("      %-42s -> %s", substr(ex$File[i], 1, 42),
                  if (is.na(ex$Sample_ID[i])) "NOT RECOGNISED" else
                    sprintf("sample %s, %s read", ex$Sample_ID[i], ifelse(ex$Direction[i] == "F", "forward", "reverse"))))
    say(sprintf("    Recognised %d of %d files. Patterns used: %s", sum(!is.na(files$Sample_ID[cand])), sum(cand),
                paste(unique(na.omit(files$Name_Pattern[cand])), collapse = ", ")))
  }
  show_examples()
  if (is_asking() && !ask_yes_no("Does this look right?", TRUE)) {
    say("    Built-in patterns:")
    for (p in names(NAME_PATTERNS)) say(sprintf("      %-17s %s", p, NAME_PATTERNS[[p]]$label))
    say("    You can write your own pattern. It must contain (?<id>...) for the sample and (?<dir>...) for F/R.")
    say("    Example for 'Sample12_Fwd.ab1':  ^(?<id>[^_]+)_(?<dir>F|R)")
    repeat {
      rx <- ask_text("Your pattern (regular expression)", "")
      if (!nzchar(rx)) break
      test <- tryCatch(match_names(files$Name[cand], rx), error = function(e) NULL)
      if (is.null(test) || !grepl("(?<id>", rx, fixed = TRUE) || !grepl("(?<dir>", rx, fixed = TRUE)) {
        say("    That pattern is not valid or lacks (?<id>...) / (?<dir>...). Try again."); next
      }
      S$custom_pattern <- rx
      pats <- rank_patterns(files$Name[cand], S$name_patterns, S$custom_pattern)
      parsed <- parse_names(files$Name, pats)
      files$Sample_ID <- parsed$id; files$Direction <- parsed$dir
      files$Primer <- parsed$primer; files$Name_Pattern <- parsed$pattern
      show_examples()
      if (ask_yes_no("Use this pattern?", TRUE)) break
    }
  }

  # groups
  groups <- sort(unique(files$Group[use]))
  if (S$group_level > 0 && length(groups) > 1) {
    say(sprintf("    Top-level folders found: %s", paste(groups, collapse = " | ")))
    if ("(top folder)" %in% groups)
      say("    Note: some .ab1 files sit directly in the input folder, not in a sub-folder; they form the group '(top folder)'.")
    if (!ask_yes_no("Treat these folders as experimental groups to compare in the charts?", TRUE)) {
      S$group_level <- 0; files$Group <- "All"
    }
  }

  # pairing
  files$Status <- ifelse(!use, "Skipped: duplicate copy",
                  ifelse(files$Is_Control, "Negative control",
                  ifelse(is.na(files$Sample_ID), "Skipped: name not recognised", "Used")))
  files$Pair_Key <- if (S$pair_within == "folder") paste(files$Folder, files$Sample_ID, sep = "||") else
                      paste(files$Group, files$Sample_ID, sep = "||")
  if (!any(files$Status == "Used"))
    stop("None of the file names could be understood, so no samples can be paired.\n",
         "  Run the script again, answer 'n' to 'Does this look right?' and enter your own pattern,\n",
         "  e.g. ^(?<id>[^_]+)_(?<dir>[FR])   (see README.md, 'File names it understands').", call. = FALSE)

  # ---------------------------------------------------------------- STEP 3
  step_header(3, "Reading files and trimming low-quality ends")
  lesson("Quality scores (Phred)",
         "Every base call has a Phred quality score Q = -10 x log10(probability the base is wrong). Q10 = 1 error in 10 bases, Q20 = 1 in 100 (99% accurate), Q30 = 1 in 1,000, Q40 = 1 in 10,000.",
         "The first ~20-50 bases of a Sanger read are messy (primer region, dye blobs) and the end fades as the signal weakens. These parts must be removed before BLAST.",
         sprintf("Method: a window of %d bases slides along the read; we keep everything from the first to the last window whose average quality is at least Q%d.", S$trim_window, S$trim_qv))
  quiz("A base has quality Q30. What is the chance that it is wrong?",
       c("1 in 30", "1 in 100", "1 in 1,000", "1 in 30,000"), 3,
       "Q = -10 x log10(P), so P = 10^(-30/10) = 0.001, i.e. 1 in 1,000. That is why Q30 is often called '99.9% accurate'.")
  if (is_asking() && !ask_yes_no(sprintf("Use the recommended trimming settings (window %d, Q%d)?", S$trim_window, S$trim_qv), TRUE)) {
    S$trim_window <- ask_number("Window size (bases)", S$trim_window, 5, 100, whole = TRUE)
    S$trim_qv     <- ask_number("Minimum average quality in the window", S$trim_qv, 5, 50, whole = TRUE)
  }

  to_read <- which(files$Status %in% c("Used", "Negative control"))
  reads <- vector("list", nrow(files))
  for (k in seq_along(to_read)) {
    i <- to_read[k]
    progress(k, length(to_read), "reading")
    r <- read_ab1(files$Full_Path[i])
    r$trim <- if (r$ok) quality_trim(r$seq, r$qv, S$trim_window, S$trim_qv) else
      list(seq = "", qv = integer(0), start = NA, end = NA, length = 0L)
    reads[[i]] <- r
  }
  files$Raw_Length <- vapply(reads, function(r) if (is.null(r)) NA_real_ else nchar(r$seq), 0)
  files$Mean_QV_Raw <- vapply(reads, function(r) if (is.null(r) || !length(r$qv)) NA_real_ else round(mean(r$qv), 1), 0)
  files$Trimmed_Length <- vapply(reads, function(r) if (is.null(r)) NA_real_ else r$trim$length, 0)
  files$Trim_Start <- vapply(reads, function(r) if (is.null(r)) NA_real_ else as.numeric(r$trim$start), 0)
  files$Trim_End <- vapply(reads, function(r) if (is.null(r)) NA_real_ else as.numeric(r$trim$end), 0)
  files$Pct_Q20_Trimmed <- vapply(reads, function(r) if (is.null(r) || !r$trim$length) NA_real_ else
    round(100 * mean(r$trim$qv >= 20), 1), 0)
  files$Read_Error <- vapply(reads, function(r) if (is.null(r)) "" else r$error, "")

  rd <- files[files$Status == "Used", ]
  say(sprintf("    Reads used: %d   median raw length %d bp   median trimmed length %d bp",
              nrow(rd), round(median(rd$Raw_Length, na.rm = TRUE)), round(median(rd$Trimmed_Length, na.rm = TRUE))))
  say(sprintf("    Reads with >= %d good bases: %d (%d%%)", S$min_single_read,
              sum(rd$Trimmed_Length >= S$min_single_read, na.rm = TRUE),
              round(100 * mean(rd$Trimmed_Length >= S$min_single_read, na.rm = TRUE))))
  ctrl <- files[files$Status == "Negative control", ]
  if (nrow(ctrl)) {
    say(sprintf("    Negative controls: %d file(s). Usable bases: %s", nrow(ctrl), paste(ctrl$Trimmed_Length, collapse = ", ")))
    if (any(ctrl$Trimmed_Length >= 300, na.rm = TRUE))
      say("    WARNING: a negative control produced a long readable sequence - possible contamination!")
    else say("    Good: negative controls gave no long readable sequence.")
  }

  # if the same sample+direction appears twice in a folder (re-injection), keep the better read
  used <- which(files$Status == "Used")
  dkey <- paste(files$Pair_Key[used], files$Direction[used])
  ord <- used[order(dkey, -files$Trimmed_Length[used])]
  worse <- ord[duplicated(paste(files$Pair_Key[ord], files$Direction[ord]))]
  files$Status[worse] <- "Skipped: another read of this sample/direction was better"

  # ---------------------------------------------------------------- STEP 4
  step_header(4, "Merging forward + reverse reads (consensus and error correction)")
  lesson("Consensus and error correction",
         "The reverse read comes from the opposite DNA strand. To line it up with the forward read we REVERSE-COMPLEMENT it: reverse the order and swap A<->T and C<->G.",
         "Where the two reads overlap they should agree. Where they disagree, one read made an error: we keep the base with the higher quality score. If both are equally good we write an IUPAC ambiguity code (R = A/G, Y = C/T ...). The parts covered by only one read are copied from that read.",
         sprintf("Merging needs at least %d overlapping bases with >= %d%% agreement. If the reads do not overlap, the longer single read is used (if it is >= %d bp).",
                 S$min_overlap, S$min_overlap_identity, S$min_single_read))
  quiz("What is the reverse complement of 5'-AACG-3'?", c("5'-CGTT-3'", "5'-GCAA-3'", "5'-TTGC-3'", "5'-AACG-3'"), 1,
       "Complement AACG -> TTGC, then reverse it -> CGTT. Try it in R:  Biostrings::reverseComplement(Biostrings::DNAString(\"AACG\"))")
  if (is_asking() && !ask_yes_no(sprintf("Keep the length rules (single read >= %d bp, final sequence >= %d bp)?",
                                        S$min_single_read, S$min_consensus_for_blast), TRUE)) {
    say("    Shorter sequences give more samples but less certain identifications (500 bp is a common minimum).")
    S$min_single_read <- ask_number("Minimum single-read length", S$min_single_read, 200, 1500, whole = TRUE)
    S$min_consensus_for_blast <- ask_number("Minimum final length for BLAST", S$min_consensus_for_blast, 200, 1600, whole = TRUE)
  }

  used <- files[files$Status == "Used", ]
  keys <- unique(used$Pair_Key)
  if (is.finite(S$max_samples) && length(keys) > S$max_samples) {
    say(sprintf("    Test run: only the first %d of %d samples.", S$max_samples, length(keys)))
    keys <- keys[seq_len(S$max_samples)]
  }
  pair_rows <- vector("list", length(keys))
  for (k in seq_along(keys)) {
    progress(k, length(keys), "merging")
    sub <- used[used$Pair_Key == keys[k], ]
    fi <- match(sub$Full_Path[sub$Direction == "F"][1], files$Full_Path)
    ri <- match(sub$Full_Path[sub$Direction == "R"][1], files$Full_Path)
    fwd <- if (!is.na(fi)) reads[[fi]] else NULL
    rev <- if (!is.na(ri)) reads[[ri]] else NULL
    cons <- build_consensus(fwd, rev, S)
    pair_rows[[k]] <- data.frame(
      Sample_Key = sprintf("S%04d", k), Group = sub$Group[1], Run = sub$Run[1], Folder = sub$Folder[1],
      Sample_ID = sub$Sample_ID[1],
      Reads = if (!is.na(fi) && !is.na(ri)) "F + R" else if (!is.na(fi)) "F only" else "R only",
      Forward_File = if (!is.na(fi)) files$File[fi] else "", Reverse_File = if (!is.na(ri)) files$File[ri] else "",
      Forward_Path = if (!is.na(fi)) files$Full_Path[fi] else "", Reverse_Path = if (!is.na(ri)) files$Full_Path[ri] else "",
      F_Trimmed = if (!is.na(fi)) files$Trimmed_Length[fi] else NA,
      R_Trimmed = if (!is.na(ri)) files$Trimmed_Length[ri] else NA,
      Method = cons$Method, Overlap_bp = cons$Overlap_bp, Overlap_Identity = cons$Overlap_Identity,
      Bases_Corrected = cons$Bases_Corrected, Ambiguities_Created = cons$Ambiguities_Created,
      Indels_Resolved = cons$Indels_Resolved, Length = cons$Length, Mean_QV = cons$Mean_QV,
      Ambiguous_Bases = cons$Ambiguous_Bases, Pct_Ambiguous = cons$Pct_Ambiguous,
      Expected_Errors = cons$Expected_Errors, Errors_per_kb = cons$Errors_per_kb,
      Pass = cons$Pass, Fail_Reason = cons$Reason, Note = cons$Note, Sequence = cons$Sequence,
      stringsAsFactors = FALSE)
  }
  pairs <- do.call(rbind, pair_rows)
  pairs$Sample_Label <- vapply(seq_len(nrow(pairs)), function(i) {
    parts <- c(if (pairs$Group[i] != "All") pairs$Group[i], if (nzchar(pairs$Run[i])) pairs$Run[i], pairs$Sample_ID[i])
    paste(parts[nzchar(parts)], collapse = " / ")
  }, "")
  tab <- table(factor(pairs$Method, levels = c("Consensus F+R", "Single read (F)", "Single read (R, reverse-complemented)", "None")))
  say(sprintf("    Samples: %d  |  merged F+R: %d  |  single F: %d  |  single R: %d  |  not usable: %d",
              nrow(pairs), tab[1], tab[2], tab[3], tab[4]))
  say(sprintf("    Passed QC (ready for BLAST): %d   |   Base disagreements corrected: %d",
              sum(pairs$Pass), sum(pairs$Bases_Corrected)))
  if (sum(pairs$Method == "Consensus F+R"))
    say(sprintf("    Median length: merged %d bp vs single reads %d bp",
                round(median(pairs$Length[pairs$Method == "Consensus F+R"])),
                round(median(c(pairs$F_Trimmed, pairs$R_Trimmed), na.rm = TRUE))))

  # ---------------------------------------------------------------- STEP 5
  step_header(5, "Saving sequences (FASTA) and the QC report")
  lesson("The FASTA format",
         "FASTA is the simplest sequence format: a header line that starts with '>' followed by the sequence. You can paste it into NCBI BLAST, EzBioCloud, or open it in MEGA or UGENE.",
         "> >S0001 Swab 20 degree / 8  length=1402",
         "> AGAGTTTGATCCTGGCTCAGGATGAACGCTGGCGGCGTGCCTAATACATGCAAGTCG...")
  passed <- pairs[pairs$Pass, ]
  fasta_file <- file.path(S$output_dir, paste0(S$output_prefix, "_sequences_passed.fasta"))
  writeLines(if (nrow(passed)) paste0(">", passed$Sample_Key, " ", passed$Sample_Label, " length=", passed$Length,
                                       " method=", gsub(" ", "_", passed$Method), "\n", passed$Sequence) else character(0),
             fasta_file)
  qc_pdf <- optional_step("The QC report", make_qc_pdf(files[files$Status == "Used" | grepl("better", files$Status), ], pairs, S), NULL)
  say("    ", fasta_file)
  if (!is.null(qc_pdf)) say("    ", qc_pdf)

  # ---------------------------------------------------------------- STEP 6
  step_header(6, "Comparing sequences with NCBI (BLAST)")
  lesson("What BLAST tells you",
         "BLAST compares your sequence with millions of database sequences and lists the most similar ones. Three numbers matter: % IDENTITY (how many aligned bases are identical), QUERY COVER (how much of YOUR sequence is aligned) and E-VALUE (how many equally good matches you would expect by pure chance; smaller is better, 0 is perfect).",
         "Database choice matters. '16S rRNA (type strains)' holds curated sequences from officially described species - the best choice for naming bacteria. 'core_nt'/'nt' holds everything in GenBank, including many 'uncultured bacterium' entries and some mislabelled ones.",
         "NCBI asks scripts to wait at least 10 seconds between searches and to check for results no more than once a minute. The script obeys these rules, so be patient - and finished searches are saved, so if R stops you can simply run again.")
  S$run_blast <- S$run_blast && nrow(passed) > 0 && ask_yes_no(sprintf("Run BLAST now for %d sequence(s)? (needs internet)", nrow(passed)), TRUE)
  blast_res <- list(); hits_all <- NULL; id_tab <- NULL
  if (S$run_blast) {
    db_choices <- c("16S" = "16S rRNA, type strains only (recommended for bacteria)",
                    "core_nt" = "core_nt (most of GenBank, faster than nt)",
                    "nt" = "nt (all of GenBank nucleotide - slowest)")
    if (is_asking())
      S$blast_database <- names(db_choices)[ask_choice("Which database?", unname(db_choices),
                                                         match(S$blast_database, names(db_choices), 1))]
    S <- setup_ncbi(S)
    if (is_asking() && nrow(passed) > 5 && ask_yes_no("Do a quick test with only 3 samples first?", FALSE))
      passed <- passed[1:3, ]
    blast_res <- run_all_blast(passed[, c("Sample_Key", "Sequence")], S)

    # ---------------------------------------------------------------- STEP 7
    step_header(7, "Fetching taxonomy and identifying each sample")
    hits_all <- do.call(rbind, lapply(names(blast_res), function(k) {
      h <- blast_res[[k]]$hits
      if (is.null(h) || !nrow(h)) return(NULL)
      cbind(Sample_Key = k, h, stringsAsFactors = FALSE)
    }))
    if (!is.null(hits_all) && nrow(hits_all)) {
      say(sprintf("    Looking up NCBI taxonomy for %d unique accessions ...", length(unique(hits_all$Accession))))
      hits_all <- add_taxonomy(hits_all, S)
      if (all(hits_all$Taxonomy_Source == "BLAST description"))
        say("    NCBI Taxonomy could not be reached - genus/species were read from the hit descriptions instead.")
    }
    lesson("Is the top BLAST hit the answer? Not always!",
           sprintf("Rule 1 - similarity: to name a SPECIES you need >= %s%% identity (Janda & Abbott 2007; CLSI MM18); a GENUS needs >= %s%% (CLSI MM18). Below that only higher ranks are safe (family %s%%, order %s%%, class %s%%, phylum %s%% - median values from Yarza et al. 2014).",
                   S$id_species, S$id_genus, S$id_family, S$id_order, S$id_class, S$id_phylum),
           sprintf("Rule 2 - separation: a species is only named if it beats every OTHER species by at least %s%% identity (CLSI MM18). If several species match about equally well, 16S cannot tell them apart (classic examples: Bacillus cereus / anthracis / thuringiensis, Escherichia coli / Shigella). Then we report only the genus and list the competitors.", S$tie_margin),
           "Rule 3 - ignore hits named 'uncultured bacterium' or 'unidentified': they cannot name your isolate.")
    quiz("Your best hit is 98.4% identical to Staphylococcus aureus. What should you report?",
         c("Staphylococcus aureus", "Staphylococcus sp. (genus level)", "Nothing - BLAST failed", "Bacillota (phylum) only"), 2,
         sprintf("98.4%% is above the genus threshold (%s%%) but below the species threshold (%s%%), so 'Staphylococcus sp.' is the honest answer.", S$id_genus, S$id_species))

    id_rows <- lapply(seq_len(nrow(passed)), function(i) {
      k <- passed$Sample_Key[i]
      br <- blast_res[[k]]
      h <- if (!is.null(hits_all)) hits_all[hits_all$Sample_Key == k, , drop = FALSE] else NULL
      idr <- identify_sample(h, S)
      if (isTRUE(passed$Pct_Ambiguous[i] > S$prefer_clean_pct) && idr$Assigned_Rank != "Species")
        idr$Note <- paste0(idr$Note, if (nzchar(idr$Note)) "; " else "",
                           sprintf("%.1f%% ambiguous bases limit the possible identity (re-sequencing may allow a species ID)",
                                   passed$Pct_Ambiguous[i]))
      top <- if (!is.null(h) && nrow(h)) h[1, ] else NULL
      data.frame(Sample_Key = k, Group = passed$Group[i], Run = passed$Run[i], Sample_ID = passed$Sample_ID[i],
                 Sample_Label = passed$Sample_Label[i], Sequence_Length = passed$Length[i], Method = passed$Method[i],
                 Pct_Ambiguous = passed$Pct_Ambiguous[i],
                 BLAST_Status = br$status %||% "Not run", BLAST_RID = br$rid %||% NA,
                 Assigned_Name = idr$Assigned_Name, Assigned_Rank = idr$Assigned_Rank, Confidence = idr$Confidence,
                 Best_Identity = idr$Best_Identity, Query_Cover = idr$Query_Cover,
                 Competing_Species = idr$Competing_Species, Note = idr$Note,
                 Top_Hit_Description = if (!is.null(top)) top$Description else NA,
                 Top_Hit_Accession = if (!is.null(top)) top$Accession else NA,
                 Top_Hit_Identity = if (!is.null(top)) top$Pct_Identity else NA,
                 Top_Hit_E_Value = if (!is.null(top)) top$E_Value else NA,
                 as.data.frame(idr[RANKS], stringsAsFactors = FALSE), stringsAsFactors = FALSE)
    })
    id_tab <- do.call(rbind, id_rows)
    conf <- table(factor(id_tab$Confidence, levels = c("High", "Medium", "Low", "None")))
    say(sprintf("    Identified to species: %d  |  genus: %d  |  higher rank: %d  |  not identified: %d",
                conf["High"], conf["Medium"], conf["Low"], conf["None"]))
    fails <- id_tab$BLAST_Status[!id_tab$BLAST_Status %in% c("Success", "No hits")]
    if (length(fails)) say(sprintf("    %d sample(s) had BLAST problems - run the script again to retry them (finished ones are cached).", length(fails)))
  } else {
    say("    BLAST skipped. You can BLAST the FASTA file by hand at https://blast.ncbi.nlm.nih.gov,")
    say("    or run this script again later (settings are saved).")
  }

  # ---------------------------------------------------------------- STEP 8
  step_header(8, "Writing the Excel report and charts")
  lesson("Reading the charts",
         "Pie charts show proportions within one group. To COMPARE groups (for example 20 degrees vs room temperature) a stacked bar chart is easier to read, because bars share the same axis - both are produced when you have groups.",
         "Only the carefully assigned names are plotted, so a sample identified only to genus appears as '(not identified to species)' in the species chart. That is honest reporting, not a failure.")
  chart_files <- character(0)
  count_tab <- NULL
  if (!is.null(id_tab) && nrow(id_tab)) {
    chart_files <- optional_step("The charts", make_charts(id_tab, S), character(0))
    count_tab <- do.call(rbind, lapply(RANKS, function(r) {
      a <- chart_counts(id_tab, r, modifyList(S, list(chart_top_n = Inf)), by_group = TRUE)
      b <- chart_counts(id_tab, r, modifyList(S, list(chart_top_n = Inf)), by_group = FALSE)
      x <- rbind(b, a); if (is.null(x)) return(NULL)
      cbind(Rank = r, as.data.frame(x))
    }))
  }
  review_pdf <- list(file = NULL, table = NULL)
  if (isTRUE(S$chromatogram_review)) {
    review_pdf <- optional_step("The chromatogram review", make_chromatogram_pdf(files, pairs, id_tab, S),
                                list(file = NULL, table = NULL))
    if (!is.null(review_pdf$file))
      say(sprintf("    %d sample(s) flagged for a look at their chromatograms (%d drawn).",
                  nrow(review_pdf$table), sum(review_pdf$table$Shown)))
  }
  skipped <- files[files$Status != "Used", c("File", "Folder", "Status", "Duplicate_Of", "Raw_Length", "Trimmed_Length")]
  read_qc <- files[!is.na(files$Raw_Length), c("File", "Folder", "Group", "Run", "Sample_ID", "Direction", "Primer",
                                              "Name_Pattern", "Status", "Raw_Length", "Mean_QV_Raw", "Trim_Start",
                                              "Trim_End", "Trimmed_Length", "Pct_Q20_Trimmed", "Read_Error")]
  pair_qc <- pairs[, setdiff(names(pairs), c("Sequence", "Forward_Path", "Reverse_Path"))]
  seq_sheet <- pairs[pairs$Length > 0, c("Sample_Key", "Sample_Label", "Group", "Sample_ID", "Method", "Length", "Pass", "Sequence")]
  hits_sheet <- if (!is.null(hits_all)) merge(pairs[, c("Sample_Key", "Sample_Label")], hits_all, by = "Sample_Key") else NULL
  sheets <- list(Read_Me = readme_sheet(S), Identification = id_tab, Review_List = review_pdf$table,
                 Pair_QC = pair_qc, Read_QC = read_qc,
                 BLAST_Hits = hits_sheet, Taxa_Counts = count_tab, Sequences = seq_sheet,
                 Skipped_Files = skipped, Settings = settings_table(S))
  xlsx <- write_excel(sheets, S)
  if (!is.null(id_tab)) write.csv(id_tab, file.path(S$output_dir, paste0(S$output_prefix, "_Identification.csv")), row.names = FALSE)
  save_settings(S)
  methods_file <- optional_step("The methods paragraph", write_methods(files, pairs, id_tab, S), NULL)
  for (f in c(xlsx, chart_files, review_pdf$file, methods_file)) say("    ", f)
  lesson("Writing it up",
         "A ready-made METHODS paragraph with this run's settings and numbers was written to the _Methods.txt file. It is a starting point: read it, check that it describes what you did, and edit it into your own words. Keep the references.",
         "Your results section should report how many samples passed, how many were identified to species vs genus, and WHY the rest were not (short reads, double peaks, close relatives). A genus-level result is a finding, not a failure.")

  # ---------------------------------------------------------------- STEP 9
  step_header(9, "Summary and what to check next")
  mins <- round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)
  say(sprintf("    Files: %d found, %d duplicates skipped, %d unrecognised, %d negative controls",
              nrow(files), sum(files$Status == "Skipped: duplicate copy"),
              sum(files$Status == "Skipped: name not recognised"), sum(files$Status == "Negative control")))
  say(sprintf("    Samples: %d  |  passed QC: %d  |  run time %.1f min", nrow(pairs), sum(pairs$Pass), mins))
  review <- pairs[(!pairs$Pass) | nzchar(pairs$Note), c("Sample_Key", "Sample_Label", "Method", "Fail_Reason", "Note")]
  if (!is.null(id_tab)) {
    low <- id_tab[id_tab$Confidence %in% c("Low", "None"), "Sample_Key"]
    if (length(low)) say(sprintf("    %d sample(s) have low/no identification confidence - see the 'Note' column.", length(low)))
  }
  if (nrow(review)) {
    say(sprintf("    %d sample(s) need a look (failed QC or have a note). First few:", nrow(review)))
    for (i in seq_len(min(5, nrow(review))))
      say(sprintf("      %s  %-35s %s", review$Sample_Key[i], substr(review$Sample_Label[i], 1, 35),
                  substr(paste(review$Fail_Reason[i], review$Note[i]), 1, 70)))
    if (!is.null(review_pdf$file)) say("    Their chromatograms are drawn in: ", basename(review_pdf$file))
  }
  if (.pipe$quiz_score["asked"] > 0)
    say(sprintf("    Quiz score: %d / %d", .pipe$quiz_score["right"], .pipe$quiz_score["asked"]))
  lesson("Next steps - practise in the Console",
         "Open your results in R:",
         sprintf("> res <- openxlsx::read.xlsx(\"%s\", sheet = \"Identification\")", xlsx),
         "> table(res$Assigned_Rank)",
         "Look at the chromatogram of a sample that failed or had many corrections:",
         sprintf("> ab <- sangerseqR::read.abif(\"%s\")", if (nrow(rd)) rd$Full_Path[1] else "file.ab1"),
         "> sangerseqR::chromatogram(sangerseqR::sangerseq(ab), width = 100, trim5 = 30, trim3 = 100)",
         "Free chromatogram viewers: UGENE, FinchTV, SnapGene Viewer. Re-sequence samples that failed.")
  say("")
  say("  Want to see what happens with other numbers? Read PLAY_AROUND.md")
  say("  Done. Log file: ", .pipe$log)
  invisible(list(files = files, pairs = pairs, identification = id_tab, hits = hits_all, settings = S))
}


# =============================================================================
# 13. PLAYGROUND: try different numbers in seconds  (see PLAY_AROUND.md)
# =============================================================================
#   options(sanger.no_run = TRUE); source("Sanger_Pipeline.R")
#   play <- load_for_play("Input")                                  # reads the files once
#   explore_settings(play, min_single_read = c(500, 600, 700, 800)) # QC settings, no BLAST
#   explore_identification("Output/Sanger_Results.xlsx",            # thresholds, re-uses
#                          id_species = c(98.7, 99, 99.5))          # the saved BLAST hits

# Read every .ab1 file once, so different settings can be tried quickly
load_for_play <- function(input_dir = SETTINGS$input_dir, S = SETTINGS) {
  S$input_dir <- clean_path(input_dir)
  if (!dir.exists(S$input_dir)) stop("Folder not found: ", S$input_dir, call. = FALSE)
  files <- scan_input(S)
  if (is.null(files)) stop("No .ab1 files in ", S$input_dir, call. = FALSE)
  files <- files[is.na(files$Duplicate_Of), ]
  files$Name <- tools::file_path_sans_ext(files$File)
  files <- files[!grepl(S$control_pattern, files$Name, ignore.case = TRUE), ]
  p <- parse_names(files$Name, rank_patterns(files$Name, S$name_patterns, S$custom_pattern))
  miss <- which(is.na(p$id))
  if (length(miss)) {                       # fall back to the sample name inside the file
    sm <- vapply(files$Full_Path[miss], read_smpl_name, "")
    pats <- rank_patterns(sm[!is.na(sm)], S$name_patterns, S$custom_pattern)
    if (length(pats)) { p2 <- parse_names(sm, pats); ok <- !is.na(p2$id); p[miss[ok], ] <- p2[ok, ] }
  }
  files$Sample_ID <- p$id; files$Direction <- p$dir
  files <- files[!is.na(files$Sample_ID), ]
  files$Pair_Key <- paste(files$Folder, files$Sample_ID, sep = "||")
  cat(sprintf("  Reading %d files once (duplicates and controls left out) ...\n", nrow(files)))
  raw <- lapply(seq_len(nrow(files)), function(i) {
    progress(i, nrow(files), "reading")
    read_ab1(files$Full_Path[i])
  })
  cat(sprintf("  Ready: %d samples. Now try explore_settings(play, ...)\n", length(unique(files$Pair_Key))))
  structure(list(files = files, raw = raw), class = "sanger_play")
}

# Run trimming + consensus with one set of settings and summarise the outcome
play_once <- function(play, S) {
  files <- play$files
  empty <- list(seq = "", qv = integer(0), start = NA, end = NA, length = 0L)
  trims <- lapply(play$raw, function(r) if (r$ok) quality_trim(r$seq, r$qv, S$trim_window, S$trim_qv) else empty)
  tl <- vapply(trims, function(t) as.numeric(t$length), 0)
  keys <- unique(files$Pair_Key)
  out <- lapply(keys, function(k) {
    idx <- which(files$Pair_Key == k)
    best <- function(d) {                    # if a read was repeated, use the better one
      j <- idx[files$Direction[idx] == d]
      if (length(j)) list(trim = trims[[j[which.max(tl[j])]]]) else NULL
    }
    build_consensus(best("F"), best("R"), S)
  })
  pass   <- vapply(out, function(o) isTRUE(o$Pass), TRUE)
  method <- vapply(out, function(o) o$Method, "")
  len    <- vapply(out, function(o) as.numeric(o$Length), 0)
  amb    <- vapply(out, function(o) as.numeric(o$Pct_Ambiguous %||% NA), 0)
  epk    <- vapply(out, function(o) as.numeric(o$Errors_per_kb %||% NA), 0)
  # identity cannot be higher than 100 - (ambiguous % + hidden error %)
  ceiling_id <- 100 - amb - epk / 10
  data.frame(
    Samples            = length(keys),
    Passed             = sum(pass),
    Pct_Passed         = round(100 * mean(pass), 1),
    Merged_FR          = sum(pass & method == "Consensus F+R"),
    Single_Read        = sum(pass & method != "Consensus F+R"),
    Median_Length      = if (any(pass)) round(median(len[pass])) else NA,
    Mean_Pct_Ambiguous = if (any(pass)) round(mean(amb[pass]), 2) else NA,
    Errors_per_kb      = if (any(pass)) round(mean(epk[pass]), 1) else NA,
    # a sequence can only reach the species threshold if its ambiguous bases + hidden errors leave room for it
    Species_Possible   = sum(pass & ceiling_id >= S$id_species, na.rm = TRUE),
    Median_Read_Trimmed = round(median(tl)),
    check.names = FALSE)
}

# Try several values of one or more QC settings. No BLAST needed - takes seconds.
#   explore_settings(play, trim_qv = c(15, 20, 25, 30))
#   explore_settings(play, min_single_read = c(500, 800), max_ambiguous_pct = c(1, 2, 3))
explore_settings <- function(play, ..., S = SETTINGS, plot = TRUE) {
  if (is.character(play)) play <- load_for_play(play, S)
  grid <- expand.grid(list(...), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  if (!ncol(grid)) stop("Give at least one setting to vary, e.g. explore_settings(play, trim_qv = c(15, 20, 25))", call. = FALSE)
  bad <- setdiff(names(grid), names(S))
  if (length(bad)) stop("Unknown setting(s): ", paste(bad, collapse = ", "),
                        ". Names must match SETTINGS, e.g. trim_qv, min_single_read.", call. = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    Si <- S
    for (nm in names(grid)) Si[[nm]] <- grid[[nm]][i]
    Si <- tidy_settings(Si)
    # the length rules usually move together
    if ("min_single_read" %in% names(grid) && !"min_consensus_for_blast" %in% names(grid))
      Si$min_consensus_for_blast <- Si$min_single_read
    cat(sprintf("  trying %s\n", paste(names(grid), unlist(grid[i, ]), sep = " = ", collapse = ", ")))
    cbind(grid[i, , drop = FALSE], play_once(play, Si))
  })
  res <- do.call(rbind, rows); rownames(res) <- NULL
  res$Default <- apply(res[, names(grid), drop = FALSE], 1, function(v)
    if (all(mapply(function(n, x) isTRUE(all.equal(as.numeric(x), as.numeric(S[[n]]))), names(grid), v))) "<- default" else "")
  cat("\n"); print(res, row.names = FALSE)
  if (plot && ncol(grid) == 1 && is.numeric(grid[[1]]) && nrow(res) > 1) {
    x <- names(grid)[1]
    long <- rbind(data.frame(v = res[[x]], n = res$Passed, what = "Passed QC"),
                  data.frame(v = res[[x]], n = res$Species_Possible, what = "Could reach species level"))
    print(ggplot(long, aes(x = v, y = n, color = what)) + geom_line(linewidth = 1) + geom_point(size = 2.5) +
            geom_vline(xintercept = S[[x]], linetype = 2, color = "grey50") +
            scale_color_manual(values = c("Passed QC" = "#0072B2", "Could reach species level" = "#D55E00")) +
            labs(title = paste("What happens when you change", x), subtitle = "Dashed line = default value",
                 x = x, y = "Samples", color = NULL) +
            theme_minimal(base_size = 12) + theme(legend.position = "bottom"))
  }
  invisible(res)
}

# Try different identification thresholds on BLAST hits you already have
# (reads the BLAST_Hits sheet of a finished run - no new BLAST needed).
#   explore_identification("Output/Sanger_Results.xlsx", id_species = c(98.7, 99, 99.5))
#   explore_identification("Output/Sanger_Results.xlsx", tie_margin = c(0.5, 0.8, 1), show_changes = TRUE)
explore_identification <- function(results_file = file.path(SETTINGS$output_dir, paste0(SETTINGS$output_prefix, "_Results.xlsx")),
                                   ..., S = SETTINGS, show_changes = FALSE) {
  if (!file.exists(results_file)) stop("File not found: ", results_file, call. = FALSE)
  hits <- openxlsx::read.xlsx(results_file, sheet = "BLAST_Hits")
  if (is.null(hits) || !"Pct_Identity" %in% names(hits))
    stop("This results file has no BLAST hits - run the pipeline with BLAST first.", call. = FALSE)
  for (col in c(RANKS, "Scientific_Name", "Description")) if (!col %in% names(hits)) hits[[col]] <- NA_character_
  grid <- expand.grid(list(...), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  if (!ncol(grid)) stop("Give at least one threshold to vary, e.g. id_species = c(98.7, 99, 99.5)", call. = FALSE)
  keys <- unique(hits$Sample_Key)
  labels <- hits$Sample_Label[match(keys, hits$Sample_Key)]
  call_all <- function(Si) vapply(keys, function(k) {
    r <- identify_sample(hits[hits$Sample_Key == k, , drop = FALSE], Si)
    if (is.na(r$Assigned_Name)) r$Assigned_Rank else paste0(r$Assigned_Name, " (", r$Assigned_Rank, ")")
  }, "")
  rank_of <- function(calls) ifelse(grepl("\\(Species\\)$", calls), "Species", ifelse(grepl("\\(Genus\\)$", calls), "Genus",
                           ifelse(calls == "Not identified", "None", "Higher")))
  base <- call_all(S)
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    Si <- S
    for (nm in names(grid)) Si[[nm]] <- grid[[nm]][i]
    now <- call_all(Si); rk <- rank_of(now)
    if (show_changes && any(now != base)) {
      cat(sprintf("\n  With %s, these samples change:\n", paste(names(grid), unlist(grid[i, ]), sep = " = ", collapse = ", ")))
      ch <- which(now != base)
      for (j in ch) cat(sprintf("    %-40s %s  ->  %s\n", substr(labels[j], 1, 40), base[j], now[j]))
    }
    cbind(grid[i, , drop = FALSE],
          data.frame(Samples = length(keys), Species = sum(rk == "Species"), Genus = sum(rk == "Genus"),
                     Higher_rank = sum(rk == "Higher"), Not_identified = sum(rk == "None"),
                     Changed_vs_default = sum(now != base)))
  })
  res <- do.call(rbind, rows); rownames(res) <- NULL
  cat("\n"); print(res, row.names = FALSE)
  invisible(res)
}


# Run when the file is sourced (set options(sanger.no_run = TRUE) to only load the functions)
if (!isTRUE(getOption("sanger.no_run"))) results <- main()
