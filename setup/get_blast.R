# =============================================================================
#  TaxaPeak - get BLAST+ and the NCBI 16S type-strain database (once).
#  Started by Setup_TaxaPeak.bat (step 4) and by the app (step 2, "Get BLAST+").
#
#    Rscript get_blast.R              BLAST+ (if it is not there yet) and the database
#    Rscript get_blast.R --db         a fresh copy of the database only
#    Rscript get_blast.R --program    BLAST+ again (for example a newer version)
#    Rscript get_blast.R --if-missing only what is not on this computer yet (the setup)
#
#  Everything comes from https://ftp.ncbi.nlm.nih.gov and is checked against the
#  MD5 checksum NCBI publishes next to each file. It goes into your own user
#  profile (see app/code/blastlocal.R), never into the TaxaPeak folder.
#  Each line it prints is shown by the app; lines starting with PROGRESS are
#  progress, the last line is DONE or FAILED: <reason>.
# =============================================================================
local({
  a <- commandArgs(FALSE)
  f <- gsub("~+~", " ", sub("^--file=", "", a[grep("^--file=", a)]), fixed = TRUE)
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("TP_ROOT", normalizePath(file.path(here, ".."), winslash = "/"), envir = globalenv())
})
lib <- file.path(TP_ROOT, "library", paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor)))
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
`%||%` <- function(a, b) if (is.null(a)) b else a
source(file.path(TP_ROOT, "app", "code", "blastlocal.R"))

args <- commandArgs(trailingOnly = TRUE)
only_db <- "--db" %in% args
only_prog <- "--program" %in% args
if_missing <- "--if-missing" %in% args
say <- function(...) { cat(..., "\n", sep = ""); flush(stdout()) }
fail <- function(...) {
  say("FAILED: ", ...)
  if (exists("work", envir = globalenv())) unlink(get("work", envir = globalenv()), recursive = TRUE)
  quit(save = "no", status = 1)
}

p <- tp_blast_paths()
host <- tp_blast_host()
dir.create(p$home, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(p$home)) fail("the folder ", p$home, " could not be made")
say("BLAST+ and the 16S database go to: ", p$home)
info <- if (file.exists(p$info)) tryCatch(jsonlite::read_json(p$info, simplifyVector = TRUE), error = function(e) list()) else list()
# what the database is, if it is there but not noted (for example after an interrupted setup)
note_db <- function() {
  if (!is.null(info$db_date) || !tp_blast_status(p$home)$db) return(invisible())
  d <- tp_blast_db_info(p$blastdbcmd, p$db)
  if (!is.null(d)) { info$db_title <<- d$title; info$db_date <<- d$date; info$db_seqs <<- d$seqs }
}
# a BLAST+ that is there but not noted: it is kept if it starts
if (file.exists(p$blastn) && is.null(info$version)) {
  v <- tp_blast_version(p$blastn)
  if (v$ok) { info$version <- v$version; jsonlite::write_json(info, p$info, auto_unbox = TRUE, pretty = TRUE) }
}
if (if_missing && tp_blast_status(p$home)$ready) {
  if (is.null(info$db_date)) { note_db(); jsonlite::write_json(info, p$info, auto_unbox = TRUE, pretty = TRUE) }
  say("BLAST+ and the 16S database are already on this computer. (A fresh copy of the database: in TaxaPeak, step 2.)")
  say("DONE")
  quit(save = "no", status = 0)
}

fetch_text <- function(url) {
  r <- tryCatch(curl::curl_fetch_memory(url), error = function(e) e)
  if (inherits(r, "error")) fail("NCBI could not be reached (", conditionMessage(r), "). Check the internet connection.")
  if (r$status_code != 200) fail("NCBI answered ", r$status_code, " for ", url)
  rawToChar(r$content)
}
fetch_file <- function(url, dest, label) {
  last <- -1
  h <- curl::new_handle(noprogress = FALSE, progressfunction = function(down, up) {
    if (length(down) == 2 && down[1] > 0) {
      pct <- 10 * floor(10 * down[2] / down[1])
      if (pct > last) { last <<- pct; say(sprintf("PROGRESS %s %d%% of %.0f MB", label, pct, down[1] / 1e6)) }
    }
    TRUE
  })
  r <- tryCatch(curl::curl_fetch_disk(url, dest, handle = h), error = function(e) e)
  if (inherits(r, "error")) fail("the download of ", label, " stopped (", conditionMessage(r), "). Try again later.")
  if (r$status_code != 200) fail("NCBI answered ", r$status_code, " for ", url)
}
check_md5 <- function(file, url, label) {
  want <- tp_md5_from_file(fetch_text(paste0(url, ".md5")))
  got <- unname(tolower(tools::md5sum(file)))
  if (is.na(want)) fail("NCBI's checksum for ", label, " could not be read")
  if (!identical(got, want)) fail("the download of ", label, " does not match NCBI's checksum (", got, ", expected ", want, "). Nothing was changed.")
  say("The ", label, " download matches NCBI's checksum.")
}
work <- tempfile("taxapeak_blast_")
dir.create(work)

# ---- 1. BLAST+ (blastn and blastdbcmd)
if (!only_db && (only_prog || !tp_blast_status(p$home)$program)) {
  say("Looking for the newest BLAST+ for this computer (", tp_blast_platform(), ") at NCBI ...")
  listing <- fetch_text(paste0(host, TP_BLAST_EXE_DIR))
  arc <- tp_blast_pick_archive(listing)
  if (is.null(arc)) fail("NCBI's BLAST+ folder has no archive for ", tp_blast_platform(), ".")
  url <- paste0(host, TP_BLAST_EXE_DIR, arc)
  f <- file.path(work, arc)
  say("Downloading ", arc, " ...")
  fetch_file(url, f, "BLAST+")
  check_md5(f, url, "BLAST+")
  members <- utils::untar(f, list = TRUE)
  if (!tp_tar_names_safe(members)) fail("the BLAST+ archive contains unsafe file names; it was not unpacked.")
  keep <- members[grepl("/bin/(blastn|blastdbcmd)(\\.exe)?$", members) | grepl("/bin/[^/]+\\.dll$", members, ignore.case = TRUE) |
                    grepl("^[^/]+/LICENSE$", members)]          # NCBI's public domain notice goes along
  if (!any(grepl("/bin/blastn(\\.exe)?$", keep))) fail("blastn was not found in the BLAST+ archive.")
  ex <- file.path(work, "x")
  utils::untar(f, files = keep, exdir = ex)
  # the new BLAST+ goes into bin_new and must start there before it replaces the old one
  fresh <- file.path(p$home, "bin_new")
  unlink(fresh, recursive = TRUE)
  dir.create(fresh, recursive = TRUE, showWarnings = FALSE)
  for (k in keep) {
    src <- file.path(ex, k)
    if (file.exists(src) && !file.copy(src, file.path(fresh, basename(k)), overwrite = TRUE))
      fail("could not copy ", basename(k), " to ", fresh)
  }
  np <- tp_blast_paths(p$home); np$blastn <- file.path(fresh, basename(p$blastn)); np$blastdbcmd <- file.path(fresh, basename(p$blastdbcmd))
  if (.Platform$OS.type != "windows") Sys.chmod(c(np$blastn, np$blastdbcmd)[file.exists(c(np$blastn, np$blastdbcmd))], "0755")
  v <- tp_blast_version(np$blastn)
  if (!v$ok) {
    unlink(fresh, recursive = TRUE)                   # a BLAST+ that does not start is not kept
    fail("BLAST+ was unpacked but does not start: ", v$why)
  }
  old <- file.path(p$home, "bin_old")
  unlink(old, recursive = TRUE)
  if (dir.exists(p$bin) && !file.rename(p$bin, old)) {
    unlink(fresh, recursive = TRUE)
    fail("the old BLAST+ could not be moved aside (is a BLAST search running right now?)")
  }
  if (!file.rename(fresh, p$bin)) {
    if (dir.exists(old)) file.rename(old, p$bin)
    fail("the new BLAST+ could not be put in place.")
  }
  unlink(old, recursive = TRUE)
  info$version <- v$version
  info$program_from <- arc
  jsonlite::write_json(info, p$info, auto_unbox = TRUE, pretty = TRUE)
  say("BLAST+ ", v$version, " is ready.")
}
if (!tp_blast_status(p$home)$program) fail("BLAST+ is not on this computer yet; run this again without --db.")

# ---- 2. the 16S ribosomal RNA database (Bacteria and Archaea type strains)
if (!only_prog && if_missing && tp_blast_status(p$home)$db) {
  note_db()
} else if (!only_prog) {
  url <- paste0(host, TP_BLAST_DB_FILE)
  f <- file.path(work, basename(TP_BLAST_DB_FILE))
  say("Downloading the NCBI 16S ribosomal RNA database (type strains) ...")
  fetch_file(url, f, "16S database")
  check_md5(f, url, "16S database")
  members <- utils::untar(f, list = TRUE)
  if (!tp_tar_names_safe(members)) fail("the database archive contains unsafe file names; it was not unpacked.")
  fresh <- file.path(p$home, "db_new")
  unlink(fresh, recursive = TRUE)
  dir.create(fresh)
  utils::untar(f, exdir = fresh)
  d <- tp_blast_db_info(p$blastdbcmd, fresh)
  if (is.null(d)) fail("the database was unpacked but BLAST+ cannot read it.")
  old <- file.path(p$home, "db_old")
  unlink(old, recursive = TRUE)
  if (dir.exists(p$db) && !file.rename(p$db, old)) fail("the old database could not be moved aside (is a BLAST search running?).")
  if (!file.rename(fresh, p$db)) {
    if (dir.exists(old)) file.rename(old, p$db)
    fail("the new database could not be put in place.")
  }
  unlink(old, recursive = TRUE)
  info$db_title <- d$title; info$db_date <- d$date; info$db_seqs <- d$seqs
  info$got <- format(Sys.time(), "%Y-%m-%d")
  say(sprintf("The 16S database is ready: %s sequences%s.", format(d$seqs, big.mark = ","),
              if (!is.na(d$date)) paste0(", NCBI version of ", d$date) else ""))
}

jsonlite::write_json(info, p$info, auto_unbox = TRUE, pretty = TRUE)
unlink(work, recursive = TRUE)
say("DONE")
