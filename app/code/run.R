# =============================================================================
#  TaxaPeak - starting the pipeline in a second R process and following it.
#
#  A full run can take an hour (NCBI asks scripts to wait between searches),
#  so it must not freeze the app. The app starts
#      Rscript engine/run_pipeline.R --input ... --output ... --settings ...
#  and reads what the script prints to show the progress.
# =============================================================================

# NCBI's rules for scripts (BLAST developer information). The app never goes
# below them; only the tests, which talk to a fake NCBI on this computer, do.
TP_NCBI_MIN_SUBMIT_DELAY <- 10
TP_NCBI_MIN_POLL <- 60

tp_testing <- function() tp_local_test_url(Sys.getenv("TAXAPEAK_TEST_BLAST_URL"))   # a fake NCBI on this computer only

tp_settings_json <- function(S, file) {
  keep <- S[setdiff(names(S), c("ncbi_api_key", "ncbi_email", "cache_dir"))]
  keep$max_samples <- if (is.finite(keep$max_samples)) keep$max_samples else "Inf"
  jsonlite::write_json(keep, file, auto_unbox = TRUE, pretty = TRUE)
}

tp_rscript <- function() {
  file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
}

# Start a run. Returns a list that tp_run_poll() understands.
# `choice` (optional): your own choice of reads, list(assign = ..., record = ...) from
# tp_choice_resolve() / tp_choice_record() (engine/read_choice.R).
# `blast_local` (optional): BLAST on this computer, from tp_blast_run_info() (code/blastlocal.R).
# `type_only`: name only from type strains (for core_nt / nt at NCBI; the 16S database is type strains anyway).
tp_run_start <- function(app_dir, S, ncbi = list(email = "", key = ""), choice = NULL, blast_local = NULL, type_only = FALSE) {
  if (!is.null(blast_local)) {
    S$blast_database <- "16S"            # BLAST+ on this computer searches the 16S type-strain database
    S$blast_batch_size <- 200            # no queue: fewer, bigger batches
  }
  type_only <- isTRUE(type_only) && is.null(blast_local) && !identical(S$blast_database, "16S")
  if (type_only) S$exclude_uncultured <- TRUE   # the type-material filter takes the place of this one
  if (!tp_testing()) {
    S$blast_submit_delay  <- max(S$blast_submit_delay, TP_NCBI_MIN_SUBMIT_DELAY)
    S$blast_poll_interval <- max(S$blast_poll_interval, TP_NCBI_MIN_POLL)
  } else if (nzchar(Sys.getenv("TAXAPEAK_TEST_FAST"))) {
    S$blast_submit_delay  <- 0.2        # the fake NCBI of the tests needs no waiting
    S$blast_poll_interval <- 1
  }
  S$teach_mode <- FALSE
  dir.create(S$output_dir, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(S$output_dir)) stop("The results folder could not be created: ", S$output_dir, call. = FALSE)
  run_dir <- tempfile("taxapeak_run_")
  dir.create(run_dir)
  settings_file <- file.path(run_dir, "settings.json")
  tp_settings_json(S, settings_file)
  log <- file.path(run_dir, "console.txt")
  result <- file.path(run_dir, "result.rds")
  args <- c(file.path(app_dir, "engine", "run_pipeline.R"),
            "--input", S$input_dir, "--output", S$output_dir,
            "--settings", settings_file, "--yes", if (!isTRUE(S$run_blast)) "--no-blast")
  env <- Sys.getenv()
  env <- stats::setNames(as.character(env), names(env))
  env[["R_LIBS"]] <- paste(.libPaths(), collapse = .Platform$path.sep)
  env[["NCBI_EMAIL"]] <- ncbi$email %||% ""
  env[["NCBI_API_KEY"]] <- ncbi$key %||% ""
  env[["TAXAPEAK_RESULT"]] <- result
  env <- env[!names(env) %in% c("TAXAPEAK_CHOICE", "TAXAPEAK_BLAST_LOCAL", "TAXAPEAK_TYPE_ONLY")]
  if (!is.null(blast_local)) {
    local_file <- file.path(run_dir, "blast_local.json")
    jsonlite::write_json(blast_local, local_file, auto_unbox = TRUE, pretty = TRUE)
    env[["TAXAPEAK_BLAST_LOCAL"]] <- local_file
  }
  if (type_only) env[["TAXAPEAK_TYPE_ONLY"]] <- "1"
  if (!is.null(choice)) {
    choice_file <- file.path(run_dir, "read_choice.json")
    tp_choice_write(choice$assign, choice_file)
    env[["TAXAPEAK_CHOICE"]] <- choice_file
    # the record of which read went into which sample stays with the results
    utils::write.csv(choice$record, file.path(S$output_dir, "TaxaPeak_read_choice.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  } else unlink(file.path(S$output_dir, "TaxaPeak_read_choice.csv"))   # an old list would no longer be true
  p <- processx::process$new(tp_rscript(), args, stdout = log, stderr = "2>&1", env = env,
                             cleanup_tree = TRUE, windows_hide_window = TRUE)
  list(id = basename(run_dir), p = p, log = log, result = result, run_dir = run_dir,
       started = Sys.time(), settings = S, blast = isTRUE(S$run_blast), stopped = FALSE, choice = !is.null(choice),
       local = !is.null(blast_local), type_only = type_only)
}

tp_run_stop <- function(run) {
  if (is.null(run) || !run$p$is_alive()) return(invisible(FALSE))
  ok <- tryCatch({ run$p$kill_tree(); TRUE }, error = function(e) FALSE)
  if (run$p$is_alive()) tryCatch(run$p$kill(), error = function(e) NULL)
  invisible(ok)
}

# The lines the script has printed so far. "\r" progress lines are collapsed to
# their latest state.
tp_read_console <- function(file) {
  if (!file.exists(file)) return(character(0))
  n <- file.size(file)
  if (is.na(n) || n == 0) return(character(0))
  txt <- readChar(file, n, useBytes = TRUE)
  txt <- iconv(txt, "", "UTF-8", sub = "?")
  if (is.na(txt)) return(character(0))
  txt <- gsub("\r\n", "\n", txt, fixed = TRUE)
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  vapply(strsplit(lines, "\r", fixed = TRUE), function(p) {
    p <- p[nzchar(trimws(p))]
    if (length(p)) sub("\\s+$", "", p[length(p)]) else ""
  }, "")
}

# The nine steps of the pipeline, as the app names them
TP_STEPS <- c("Find the .ab1 files", "Work out sample and direction", "Read and trim",
              "Merge forward + reverse", "Save sequences and QC", "BLAST at NCBI",
              "Taxonomy and names", "Excel report and charts", "Summary")
tp_step_names <- function(local = FALSE) {
  s <- TP_STEPS
  if (isTRUE(local)) s[6] <- "BLAST on this computer"
  s
}

# Where each step starts on the progress bar (0-1)
tp_step_start <- function(blast) {
  if (blast) c(0.02, 0.04, 0.06, 0.16, 0.26, 0.30, 0.90, 0.94, 0.99, 1)
  else       c(0.03, 0.06, 0.10, 0.45, 0.85, 0.90, 0.90, 0.92, 0.99, 1)
}

last_match <- function(pattern, lines) {
  hit <- grep(pattern, lines, perl = TRUE)
  if (!length(hit)) return(NULL)
  m <- regmatches(lines[hit[length(hit)]], regexec(pattern, lines[hit[length(hit)]], perl = TRUE))[[1]]
  list(line = hit[length(hit)], groups = m[-1])
}

# Turn the printed lines into "where are we"
tp_parse_progress <- function(lines, blast = TRUE, local = FALSE) {
  out <- list(step = 0L, detail = "Starting R and checking the packages ...", frac = 0.01,
              done = any(lines == "TAXAPEAK_DONE"), error = "")
  hdr <- grep("^ STEP (\\d+)  \\|  ", lines)
  if (length(hdr)) {
    nums <- as.integer(sub("^ STEP (\\d+)  \\|.*$", "\\1", lines[hdr]))
    out$step <- nums[length(nums)]
  }
  cur <- if (length(hdr)) lines[seq(hdr[length(hdr)], length(lines))] else lines
  start <- tp_step_start(blast)
  s <- out$step
  lo <- if (s >= 1) start[s] else 0.01
  hi <- if (s >= 1) start[min(s + 1, length(start))] else start[1]
  sub <- 0
  steps <- tp_step_names(local)
  detail <- if (s >= 1 && s <= length(steps)) steps[s] else out$detail
  if (s == 3) {
    m <- last_match("reading (\\d+)/(\\d+)", cur)
    if (!is.null(m)) { a <- as.numeric(m$groups); sub <- a[1] / a[2]; detail <- sprintf("Reading and trimming file %d of %d", a[1], a[2]) }
  } else if (s == 4) {
    m <- last_match("merging (\\d+)/(\\d+)", cur)
    if (!is.null(m)) { a <- as.numeric(m$groups); sub <- a[1] / a[2]; detail <- sprintf("Merging sample %d of %d", a[1], a[2]) }
  } else if (s == 6) {
    tot <- last_match("(\\d+) sequence\\(s\\) to BLAST in (\\d+) request", cur)
    req <- last_match("Request (\\d+) of (\\d+)", cur)
    wait <- last_match("waiting for NCBI \\.\\.\\. (\\d+) s", cur)
    cached <- last_match("(\\d+) sample\\(s\\) already BLASTed", cur)
    here <- last_match("(\\d+) sequence\\(s\\) to BLAST on this computer", cur)
    if (!is.null(here)) {
      if (!is.null(req)) { a <- as.numeric(req$groups); sub <- (a[1] - 1) / a[2] }
      detail <- sprintf("BLAST+ on this computer: %s sequences against the 16S type strains", here$groups[1])
    } else if (!is.null(req)) {
      a <- as.numeric(req$groups)
      w <- if (!is.null(wait) && wait$line > req$line) as.numeric(wait$groups[1]) else 0
      sub <- (a[1] - 1 + min(0.9, w / 300)) / a[2]
      detail <- sprintf("BLAST request %d of %d%s", a[1], a[2],
                        if (w > 0) sprintf(" - waiting for NCBI, %d s so far", w) else " - sending")
    } else if (!is.null(tot)) {
      detail <- sprintf("%s sequences to search in %s request(s)", tot$groups[1], tot$groups[2])
    } else if (!is.null(cached)) {
      detail <- sprintf("%s samples were already searched in an earlier run - reusing them", cached$groups[1])
    } else if (any(grepl("BLAST skipped", cur, fixed = TRUE))) {
      detail <- "BLAST skipped (quality check only)"; sub <- 1
    }
  }
  out$detail <- detail
  out$frac <- max(0.01, min(1, lo + (hi - lo) * max(0, min(1, sub))))
  err <- grep("^Error", lines)
  if (length(err)) {
    msg <- lines[seq(err[1], min(length(lines), err[1] + 6))]
    out$error <- paste(msg[nzchar(trimws(msg)) & msg != "Execution halted"], collapse = "\n")
  }
  if (out$done) { out$frac <- 1; out$step <- 10L; out$detail <- "Finished" }
  out
}

# Everything the Run page needs, in one call
tp_run_poll <- function(run) {
  lines <- tp_read_console(run$log)
  pr <- tp_parse_progress(lines, run$blast, isTRUE(run$local))
  alive <- run$p$is_alive()
  exit <- if (alive) NA_integer_ else run$p$get_exit_status()
  status <- if (alive) "running" else if (isTRUE(run$stopped)) "stopped" else
            if (pr$done && file.exists(run$result)) "done" else "failed"
  if (status == "failed" && !nzchar(pr$error)) {
    tail_lines <- lines[nzchar(trimws(lines))]
    pr$error <- paste(utils::tail(tail_lines, 4), collapse = "\n")
  }
  c(pr, list(status = status, exit = exit, lines = lines,
             elapsed = as.numeric(difftime(Sys.time(), run$started, units = "secs"))))
}

# After a good run: put the result file into the results folder
tp_run_keep_result <- function(run) {
  target <- file.path(run$settings$output_dir, TP_RESULT_FILE)
  ok <- tryCatch(file.copy(run$result, target, overwrite = TRUE), error = function(e) FALSE)
  if (isTRUE(ok)) target else run$result
}

tp_fmt_time <- function(secs) {
  secs <- round(secs)
  if (secs < 60) return(sprintf("%d s", secs))
  if (secs < 3600) return(sprintf("%d min %02d s", secs %/% 60, secs %% 60))
  sprintf("%d h %02d min", secs %/% 3600, (secs %% 3600) %/% 60)
}
