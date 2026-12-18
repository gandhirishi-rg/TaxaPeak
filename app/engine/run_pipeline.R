# =============================================================================
#  TaxaPeak runner. Started by the app in a second R process:
#
#    Rscript run_pipeline.R --input <dir> --output <dir> --settings <json> --yes
#
#  It loads Sanger_Pipeline.R (unchanged), runs its main() exactly as the
#  command line would, and saves what main() returns so the app can show it.
# =============================================================================

options(sanger.no_run = TRUE, warn = 1)

local({
  a <- commandArgs(FALSE)
  f <- gsub("~+~", " ", sub("^--file=", "", a[grep("^--file=", a)]), fixed = TRUE)
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  assign("TP_ENGINE_DIR", here, envir = globalenv())
})

source(file.path(TP_ENGINE_DIR, "Sanger_Pipeline.R"))

# Test switches: the self-tests point the pipeline at a fake NCBI on this computer.
# They are never set by the app itself, and only an address on this computer is accepted,
# so they cannot be used to send sequences to another server.
.tp_local <- function(u) grepl("^http://(127\\.0\\.0\\.1|localhost)(:[0-9]{1,5})?/", u)
if (.tp_local(Sys.getenv("TAXAPEAK_TEST_BLAST_URL")))  BLAST_URL  <- Sys.getenv("TAXAPEAK_TEST_BLAST_URL")
if (.tp_local(Sys.getenv("TAXAPEAK_TEST_EUTILS_URL"))) EUTILS_URL <- Sys.getenv("TAXAPEAK_TEST_EUTILS_URL")

# Privacy: the plain script writes your NCBI e-mail into the Settings sheet of the Excel
# report. Reports get passed on, so the app leaves it out. (The key is never written by
# the script.)
.tp_settings_table <- settings_table
settings_table <- function(S) {
  S$ncbi_email <- NULL
  .tp_settings_table(S)
}

# Your own choice of forward and reverse reads (Your files page). Without it, the run is
# exactly the plain script's. With it, the script is handed only the reads you chose,
# renamed in memory to "<sample>__F__<file>" / "<sample>__R__<file>", and one name
# pattern that reads that (engine/read_choice.R). Nothing on disk is renamed or copied.
.tp_choice <- Sys.getenv("TAXAPEAK_CHOICE", "")
if (nzchar(.tp_choice)) {
  source(file.path(TP_ENGINE_DIR, "read_choice.R"))
  .tp_assign <- tp_choice_read(.tp_choice)
  .tp_scan_input <- scan_input
  scan_input <- function(S) tp_choice_for_pipeline(.tp_scan_input(S), .tp_assign, S)
  rank_patterns <- function(names_vec, pattern_ids, custom = "") stats::setNames(list(TP_CHOICE_RX), TP_CHOICE_PATTERN_NAME)
  cat(sprintf("TaxaPeak: your own choice of reads is used (%d reads of %d samples).\n",
              nrow(.tp_assign), length(unique(.tp_assign$Key))))
}

# A word in the pipeline's code replaced by another, so that what it prints and writes
# stays true when BLAST runs on this computer or only against type material.
# Sanger_Pipeline.R itself is not changed - only its copy in this R process.
.tp_swap_text <- function(fun, from, to) {
  walk <- function(e) {
    if (is.character(e)) return(gsub(from, to, e, fixed = TRUE))
    if (is.call(e)) {
      parts <- as.list(e)
      for (i in seq_along(parts)) {
        if (identical(parts[[i]], quote(expr = ))) next          # an empty argument, as in x[, 1]
        if (is.character(parts[[i]]) || is.call(parts[[i]])) parts[[i]] <- walk(parts[[i]])
      }
      return(as.call(parts))
    }
    e
  }
  body(fun) <- walk(body(fun))
  fun
}

# BLAST on this computer (step 2): BLAST+ and NCBI's 16S type-strain database, set up by
# setup/get_blast.R. The same database as at NCBI, without NCBI's queue. BLAST+ writes the
# same XML as NCBI, so the pipeline reads the hits with its own code.
.tp_local <- Sys.getenv("TAXAPEAK_BLAST_LOCAL", "")
.tp_lb <- NULL
if (nzchar(.tp_local)) {
  .tp_lb <- jsonlite::read_json(.tp_local, simplifyVector = TRUE)
  if (!file.exists(.tp_lb$blastn)) stop("BLAST+ is not where it was set up: ", .tp_lb$blastn, call. = FALSE)
  blast_batch <- function(seqs, S) {
    q <- tempfile(fileext = ".fasta"); o <- tempfile(fileext = ".xml")
    on.exit(unlink(c(q, o)), add = TRUE)
    writeLines(paste0(">", names(seqs), "\n", seqs), q)
    cores <- suppressWarnings(as.integer(parallel::detectCores(logical = FALSE)))
    threads <- if (length(cores) != 1 || is.na(cores)) 1L else max(1L, min(4L, cores))
    args <- c("-task", if (isTRUE(S$megablast)) "megablast" else "blastn", "-db", .tp_lb$db, "-query", q, "-out", o,
              "-outfmt", "5", "-evalue", format(S$blast_evalue, scientific = TRUE),
              "-max_target_seqs", as.character(S$blast_max_hits), "-num_threads", as.character(threads))
    say(sprintf("      BLAST+ %s on this computer: %d sequence(s) against the 16S type-strain database ...", .tp_lb$version, length(seqs)))
    t0 <- Sys.time()
    r <- tryCatch(processx::run(.tp_lb$blastn, args, env = c("current", BLASTDB = .tp_lb$blastdb),
                                error_on_status = FALSE, timeout = 3600), error = function(e) e)
    if (inherits(r, "error")) return(list(status = paste("BLAST+ could not run:", conditionMessage(r)), rid = NA, hits = list()))
    if (r$status != 0 || !file.exists(o)) return(list(status = paste("BLAST+ failed:", trimws(paste(r$stderr, collapse = " "))), rid = NA, hits = list()))
    xml <- paste(readLines(o, warn = FALSE), collapse = "\n")
    writeLines(xml, file.path(S$cache_dir, sprintf("blast_local_%s.xml", format(Sys.time(), "%Y%m%d-%H%M%OS3"))))
    say(sprintf("      done in %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    list(status = "Success", rid = "local", hits = parse_blast_xml(xml, expected = names(seqs)))
  }
  # NCBI's database-name check does not apply here
  .pipe$db_confirmed <- TRUE; .pipe$db_confirmed_for <- "16S"
  # results of this database version are kept apart from NCBI's and from other versions
  .tp_rab <- run_all_blast
  run_all_blast <- function(seq_tbl, S) {
    S$cache_dir <- file.path(S$cache_dir, paste0("blast_on_this_computer_", .tp_lb$stamp))
    .tp_rab(seq_tbl, S)
  }
  .tp_rab <- .tp_swap_text(.tp_rab, "    %d sequence(s) to BLAST in %d request(s). This can take %d-%d minutes.",
                           "    %d sequence(s) to BLAST on this computer with BLAST+ (%d batch(es) - seconds, no NCBI queue).%.0s%.0s")
  write_methods <- .tp_swap_text(write_methods, "through the NCBI BLAST URL API",
                                 sprintf("with BLAST+ %s on this computer (database downloaded from NCBI, version of %s)",
                                         .tp_lb$version, .tp_lb$db_date %||% "unknown date"))
  cat(sprintf("TaxaPeak: BLAST runs on this computer (BLAST+ %s, 16S database of %s).\n", .tp_lb$version, .tp_lb$db_date %||% "?"))
}

# Name only from type strains (step 2) with core_nt or nt at NCBI: the search is limited to
# sequences from type material with NCBI's Entrez filter "sequence from type".
# (The 16S database holds type strains only, so it needs no filter.)
.tp_type_only <- identical(Sys.getenv("TAXAPEAK_TYPE_ONLY", ""), "1")
if (.tp_type_only) {
  blast_submit <- .tp_swap_text(blast_submit, "all [filter] NOT(environmental samples[organism] OR metagenomes[orgn])",
                                "\"sequence from type\"[filter]")
  write_methods <- .tp_swap_text(write_methods, ", excluding environmental samples and metagenomes",
                                 ", restricted to sequences from type material (NCBI Entrez filter \"sequence from type\")")
  .tp_rab2 <- run_all_blast
  run_all_blast <- function(seq_tbl, S) {
    S$cache_dir <- file.path(S$cache_dir, "type_material_only")
    .tp_rab2(seq_tbl, S)
  }
  cat("TaxaPeak: BLAST at NCBI is limited to sequences from type material.\n")
}

results <- main()
results$settings$blast_where <- if (is.null(.tp_lb)) "NCBI" else sprintf("this computer (BLAST+ %s)", .tp_lb$version)
results$settings$type_strains_only <- .tp_type_only || identical(results$settings$blast_database, "16S")

# what the app keeps of the run must hold neither the key nor the e-mail
results$settings$ncbi_api_key <- NULL
results$settings$ncbi_email <- NULL

out <- Sys.getenv("TAXAPEAK_RESULT", "")
if (!nzchar(out)) out <- file.path(results$settings$output_dir, "TaxaPeak_results.rds")
saveRDS(results, out)
cat("\nTAXAPEAK_DONE\n")
