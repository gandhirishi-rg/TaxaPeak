# =============================================================================
#  TaxaPeak - BLAST on this computer (BLAST+ and the NCBI 16S type-strain database).
#
#  Why: at NCBI every search waits in a public queue. NCBI's own estimate can be
#  hours, and TaxaPeak gives up on a request after 30 minutes. BLAST+ is NCBI's
#  own BLAST program; with the 16S ribosomal RNA database (Bacteria and Archaea
#  type strains, a few tens of MB) on this computer a search takes seconds.
#
#  Where: everything goes into your own user profile, not into the TaxaPeak folder,
#  so a new TaxaPeak version keeps it:
#      <user data>/TaxaPeak/blast/bin   blastn, blastdbcmd (and their DLLs on Windows)
#      <user data>/TaxaPeak/blast/db    16S_ribosomal_RNA.*
#      <user data>/TaxaPeak/blast/installed.json
#  Downloads come only from https://ftp.ncbi.nlm.nih.gov and are checked against
#  the MD5 checksums NCBI publishes next to them. Archives are unpacked only after
#  every name in them has been checked (no absolute paths, no "..").
#
#  Used by the app (status, the download button), by setup/get_blast.R (the
#  download itself) and, through the run settings, by engine/run_pipeline.R.
# =============================================================================

TP_BLAST_HOST <- "https://ftp.ncbi.nlm.nih.gov"
TP_BLAST_EXE_DIR <- "/blast/executables/blast+/LATEST/"
TP_BLAST_DB_NAME <- "16S_ribosomal_RNA"
TP_BLAST_DB_FILE <- "/blast/db/16S_ribosomal_RNA.tar.gz"

# The fake NCBI download server of the self-tests; only an address on this computer is accepted
tp_blast_host <- function() {
  t <- Sys.getenv("TAXAPEAK_TEST_BLAST_FTP", "")
  if (grepl("^http://(127\\.0\\.0\\.1|localhost)(:[0-9]{1,5})?$", t)) t else TP_BLAST_HOST
}

tp_blast_home <- function() {
  h <- Sys.getenv("TAXAPEAK_BLAST_HOME", "")
  if (!nzchar(h)) h <- file.path(tools::R_user_dir("TaxaPeak", "data"), "blast")
  h
}

tp_exe <- function(name) if (.Platform$OS.type == "windows") paste0(name, ".exe") else name

tp_blast_paths <- function(home = tp_blast_home()) {
  bin <- file.path(home, "bin")
  list(home = home, bin = bin, db = file.path(home, "db"), info = file.path(home, "installed.json"),
       blastn = file.path(bin, tp_exe("blastn")), blastdbcmd = file.path(bin, tp_exe("blastdbcmd")))
}

# Which BLAST+ archive fits this computer
tp_blast_platform <- function() {
  if (.Platform$OS.type == "windows") return("x64-win64")
  if (Sys.info()[["sysname"]] == "Darwin") return(if (grepl("arm|aarch", R.version$arch)) "aarch64-macosx" else "x64-macosx")
  if (grepl("aarch64|arm64", R.version$arch)) "aarch64-linux" else "x64-linux"
}

# The archive name in NCBI's "LATEST" folder listing, e.g. ncbi-blast-2.17.0+-x64-win64.tar.gz
tp_blast_pick_archive <- function(listing, platform = tp_blast_platform()) {
  rx <- sprintf("ncbi-blast-([0-9]+\\.[0-9]+\\.[0-9]+)\\+-%s\\.tar\\.gz", gsub("([.+])", "\\\\\\1", platform))
  m <- unique(regmatches(listing, gregexpr(rx, listing))[[1]])
  if (!length(m)) return(NULL)
  v <- sub(rx, "\\1", m)
  m[order(numeric_version(v), decreasing = TRUE)][1]
}

# The checksum in an NCBI .md5 file ("<md5>  <file name>")
tp_md5_from_file <- function(text) {
  m <- regmatches(text, regexpr("\\b[0-9a-fA-F]{32}\\b", text))
  if (length(m)) tolower(m) else NA_character_
}

# Names in an archive that are safe to unpack: relative, without "..", no drive letters
tp_tar_names_safe <- function(names) {
  bad <- grepl("^(/|\\\\|[A-Za-z]:)", names) | grepl("(^|[/\\\\])\\.\\.([/\\\\]|$)", names)
  !any(bad)
}

# What is installed: list(ready, program, version, db, db_title, db_date, db_seqs, reason)
tp_blast_status <- function(home = tp_blast_home()) {
  p <- tp_blast_paths(home)
  info <- if (file.exists(p$info)) tryCatch(jsonlite::read_json(p$info, simplifyVector = TRUE), error = function(e) NULL) else NULL
  # BLAST+ counts as there once get_blast.R has seen it start (it then notes its version)
  has_prog <- file.exists(p$blastn) && !is.null(info$version) && !is.na(info$version[1])
  has_db <- length(list.files(p$db, pattern = paste0("^", TP_BLAST_DB_NAME, "\\.(nal|nin|nsq|ndb)$"))) > 0
  list(ready = has_prog && has_db, program = has_prog, db = has_db, home = home,
       version = info$version %||% NA_character_, db_title = info$db_title %||% "16S ribosomal RNA (Bacteria and Archaea type strains)",
       db_date = info$db_date %||% NA_character_, db_seqs = info$db_seqs %||% NA_real_, got = info$got %||% NA_character_,
       reason = if (!has_prog) "BLAST+ is not on this computer yet." else if (!has_db) "The 16S database is not on this computer yet." else "")
}

# What the runner needs to search locally (written as JSON for engine/run_pipeline.R)
tp_blast_run_info <- function(home = tp_blast_home()) {
  st <- tp_blast_status(home)
  if (!st$ready) return(NULL)
  p <- tp_blast_paths(home)
  list(blastn = normalizePath(p$blastn, winslash = "/"), blastdb = normalizePath(p$db, winslash = "/"), db = TP_BLAST_DB_NAME,
       version = st$version, db_date = st$db_date, title = st$db_title,
       stamp = gsub("[^0-9A-Za-z]", "", paste(st$version, st$db_date)))
}

# "blastn: 2.17.0+" -> "2.17.0"; NA if the program does not start. On Windows a missing
# Microsoft runtime (Visual C++ Redistributable) shows as exit code -1073741515.
tp_blast_version <- function(blastn) {
  r <- tryCatch(processx::run(blastn, "-version", error_on_status = FALSE, timeout = 60), error = function(e) NULL)
  if (is.null(r)) return(list(ok = FALSE, version = NA_character_, why = "the program could not be started"))
  v <- regmatches(r$stdout, regexpr("[0-9]+\\.[0-9]+\\.[0-9]+", r$stdout))
  if (r$status == 0 && length(v)) return(list(ok = TRUE, version = v, why = ""))
  why <- if (r$status %in% c(-1073741515, 3221225781)) "a program library that BLAST+ needs is missing on this Windows - most likely the Microsoft Visual C++ Redistributable (x64). Install it from Microsoft (search for \"vc_redist.x64.exe\") and try again"
         else paste("exit code", r$status, trimws(r$stderr))
  list(ok = FALSE, version = NA_character_, why = why)
}

# Details of the installed database from blastdbcmd -info: list(title, date, seqs)
tp_blast_db_info <- function(blastdbcmd, dbdir, db = TP_BLAST_DB_NAME) {
  r <- tryCatch(processx::run(blastdbcmd, c("-db", db, "-info"), env = c("current", BLASTDB = dbdir),
                              error_on_status = FALSE, timeout = 120), error = function(e) NULL)
  if (is.null(r) || r$status != 0) return(NULL)
  out <- r$stdout
  title <- trimws(sub("^Database: *", "", regmatches(out, regexpr("Database: [^\r\n]+", out))))
  seqs <- suppressWarnings(as.numeric(gsub(",", "", sub(" sequences.*$", "", regmatches(out, regexpr("[0-9,]+ sequences", out))))))
  date <- trimws(sub("^Date: *", "", sub("\\s{2,}.*$", "", regmatches(out, regexpr("Date: [^\r\n\t]+", out)))))
  list(title = if (length(title)) title else NA_character_, seqs = if (length(seqs)) seqs else NA_real_,
       date = if (length(date)) date else NA_character_)
}

# Words for the page: what is installed and how old the database is
tp_blast_status_text <- function(st) {
  if (!st$ready) return(st$reason)
  sprintf("BLAST+ %s and the 16S type-strain database%s%s are on this computer.",
          st$version %|na|% "", if (!is.na(st$db_seqs)) sprintf(" (%s sequences", format(st$db_seqs, big.mark = ",")) else "",
          if (!is.na(st$db_seqs)) paste0(if (!is.na(st$db_date)) paste0(", from ", st$db_date) else "", ")") else "")
}
`%|na|%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a
