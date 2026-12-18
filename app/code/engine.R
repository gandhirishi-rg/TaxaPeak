# =============================================================================
#  TaxaPeak - the bridge between the app and the pipeline script.
#
#  The science lives in engine/Sanger_Pipeline.R (v2.2, unchanged). The app
#  never re-implements trimming, merging, BLAST or the naming rules: it calls
#  the script's own functions, and a full run starts the script itself in a
#  second R process (see run.R). So the app and the script give the same
#  results.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

TP_VERSION <- "0.4.3"

# your own choice of forward and reverse reads (shared with the runner)
source(file.path("engine", "read_choice.R"), local = TRUE)

# Packages the app cannot work without (pwalign only exists for R >= 4.4)
tp_required_packages <- function() {
  c("shiny", "bslib", "DT", "processx", "jsonlite",
    "sangerseqR", "Biostrings", if (getRversion() >= "4.4.0") "pwalign",
    "openxlsx", "httr", "curl", "xml2", "dplyr", "ggplot2")
}

tp_missing_packages <- function() {
  p <- tp_required_packages()
  p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
}

# Load the pipeline's functions into their own environment, without running it
tp_load_engine <- function(app_dir) {
  E <- new.env(parent = globalenv())
  old <- options(sanger.no_run = TRUE, sanger.skip_package_check = TRUE)
  on.exit(options(old))
  sys.source(file.path(app_dir, "engine", "Sanger_Pipeline.R"), envir = E, keep.source = FALSE)
  utils::capture.output(E$load_packages())     # attaches Biostrings, sangerseqR, ggplot2 ...
  # tests point the app at a fake NCBI on this computer (never set by the app itself)
  if (tp_local_test_url(Sys.getenv("TAXAPEAK_TEST_EUTILS_URL"))) E$EUTILS_URL <- Sys.getenv("TAXAPEAK_TEST_EUTILS_URL")
  E$.pipe$batch <- TRUE                        # never wait for the keyboard
  E$.pipe$teach <- FALSE
  E$.pipe$quiz  <- FALSE
  E
}

# Run engine code without its console chatter
tp_quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- force(expr))
  out
}

# A path typed or pasted by a student -> a clean absolute path ("" stays "")
tp_path <- function(p) {
  p <- trimws(p %||% "")
  p <- gsub('^["\']|["\']$', "", p)
  if (!nzchar(p)) return("")
  normalizePath(gsub("\\\\", "/", p), winslash = "/", mustWork = FALSE)
}

# Is this pattern usable? Returns "" when fine, otherwise the reason.
tp_check_pattern <- function(E, rx) {
  if (!nzchar(rx)) return("")
  if (!grepl("(?<id>", rx, fixed = TRUE) || !grepl("(?<dir>", rx, fixed = TRUE))
    return("The pattern must contain (?<id>...) for the sample and (?<dir>...) for F or R.")
  ok <- tryCatch({ suppressWarnings(E$match_names("F08_test", rx)); TRUE }, error = function(e) FALSE)
  if (!ok) return("This is not a valid regular expression.")
  ""
}

# ---- Step 1 + 2 of the pipeline, as a preview ---------------------------------
# The same calls, in the same order, as steps 1 and 2 of main() in the script.
# (tests/test_app.R checks that the preview and a real run agree.)
tp_scan <- function(E, S, raw = NULL) {
  S$input_dir <- E$clean_path(S$input_dir)
  files <- raw %||% E$scan_input(S)
  if (is.null(files)) return(NULL)
  use <- if (isTRUE(S$remove_duplicates)) is.na(files$Duplicate_Of) else rep(TRUE, nrow(files))
  files$Name <- tools::file_path_sans_ext(files$File)
  files$Is_Control <- grepl(S$control_pattern, files$Name, ignore.case = TRUE)
  cand <- use & !files$Is_Control
  pats <- E$rank_patterns(files$Name[cand], S$name_patterns, S$custom_pattern)
  parsed <- E$parse_names(files$Name, pats)
  miss <- which(cand & is.na(parsed$id))
  if (length(miss)) {                       # the sample name stored inside the file
    sm <- vapply(files$Full_Path[miss], E$read_smpl_name, "")
    pats_sm <- E$rank_patterns(sm[!is.na(sm)], S$name_patterns, S$custom_pattern)
    p2 <- E$parse_names(sm, if (length(pats_sm)) pats_sm else pats)
    ok2 <- !is.na(p2$id)
    parsed[miss[ok2], ] <- p2[ok2, ]
    parsed$pattern[miss[ok2]] <- paste0(p2$pattern[ok2], " (name inside .ab1)")
  }
  files <- cbind(files, Sample_ID = parsed$id, Direction = parsed$dir, Primer = parsed$primer,
                 Name_Pattern = parsed$pattern, stringsAsFactors = FALSE)
  files$Status <- ifelse(!use, "Skipped: duplicate copy",
                  ifelse(files$Is_Control, "Negative control",
                  ifelse(is.na(files$Sample_ID), "Skipped: name not recognised", "Used")))
  files$Pair_Key <- if (S$pair_within == "folder") paste(files$Folder, files$Sample_ID, sep = "||") else
                      paste(files$Group, files$Sample_ID, sep = "||")
  files
}

# Numbers for the tiles on the Files page
tp_scan_summary <- function(files) {
  used <- files[files$Status == "Used", , drop = FALSE]
  keys <- unique(used$Pair_Key)
  dirs <- tapply(used$Direction, used$Pair_Key, function(d) paste(sort(unique(d)), collapse = ""))
  list(files = nrow(files), used = nrow(used),
       duplicates = sum(files$Status == "Skipped: duplicate copy"),
       unrecognised = sum(files$Status == "Skipped: name not recognised"),
       controls = sum(files$Status == "Negative control"),
       samples = length(keys),
       paired = sum(dirs == "FR"), f_only = sum(dirs == "F"), r_only = sum(dirs == "R"),
       groups = sort(unique(used$Group)),
       folders = length(unique(files$Folder)))
}

# ---- Playground: read some samples once, then try numbers in seconds ----------
# Picks n samples spread evenly over the data set and reads their files with the
# pipeline's read_ab1(). `cache` is an environment that keeps reads already done.
tp_play_keys <- function(files, n) {
  keys <- unique(files$Pair_Key[files$Status == "Used"])
  if (is.finite(n) && length(keys) > n) keys <- keys[unique(round(seq(1, length(keys), length.out = n)))]
  keys
}

tp_play_load <- function(E, files, keys, cache, on_progress = function(i, n) NULL) {
  sub <- files[files$Status == "Used" & files$Pair_Key %in% keys, , drop = FALSE]
  todo <- sub$Full_Path[!vapply(sub$Full_Path, function(p) exists(p, envir = cache, inherits = FALSE), TRUE)]
  for (i in seq_along(todo)) {
    assign(todo[i], E$read_ab1(todo[i]), envir = cache)
    on_progress(i, length(todo))
  }
  raw <- lapply(sub$Full_Path, function(p) get(p, envir = cache, inherits = FALSE))
  structure(list(files = sub, raw = raw), class = "sanger_play")
}

# One try with one set of numbers (the pipeline's own play_once)
tp_play_once <- function(E, play, S) tp_quiet(E$play_once(play, E$tidy_settings(S)))

# Try a range of values of one setting (the pipeline's own explore_settings)
tp_play_sweep <- function(E, play, id, values, S) {
  arg <- list(values); names(arg) <- tp_engine_name(id)
  S <- E$tidy_settings(S)
  res <- tp_quiet(do.call(E$explore_settings, c(list(play), arg, list(S = S, plot = FALSE))))
  names(res)[1] <- "Value"
  res
}

# ---- Lessons and quizzes, read from the script itself --------------------------
# The script holds its lessons as lesson(...) and quiz(...) calls inside main().
# Reading them from there means the app can never teach something different
# from the script.
tp_lessons <- function(E, S = E$SETTINGS) {
  out <- list()
  step <- list(n = 0, title = "Before you start")
  ev <- new.env(parent = E)
  ev$S <- S
  ev$xlsx <- "Output/Sanger_Results.xlsx"
  ev$rd <- data.frame(Full_Path = "my_file.ab1", stringsAsFactors = FALSE)
  val <- function(a) tryCatch(eval(a, ev), error = function(e) NULL)
  is_empty <- function(cl, i) is.symbol(cl[[i]]) && !nzchar(as.character(cl[[i]]))
  walk <- function(x) {
    if (!is.call(x)) return(invisible())
    f <- x[[1]]
    if (is.symbol(f)) {
      fn <- as.character(f)
      if (fn == "step_header") {
        step <<- list(n = val(x[[2]]) %||% step$n, title = val(x[[3]]) %||% "")
        return(invisible())
      }
      if (fn == "lesson") {
        a <- lapply(as.list(x)[-1], val)
        paras <- unlist(a[-1])
        if (length(paras))
          out[[length(out) + 1]] <<- list(type = "lesson", step = step$n, step_title = step$title,
                                          title = a[[1]] %||% "Lesson", paras = as.character(paras))
        return(invisible())
      }
      if (fn == "quiz") {
        a <- lapply(as.list(x)[-1], val)
        if (length(a) >= 4 && !any(vapply(a[1:4], is.null, TRUE)))
          out[[length(out) + 1]] <<- list(type = "quiz", step = step$n, step_title = step$title,
                                          question = a[[1]], options = as.character(a[[2]]),
                                          correct = as.integer(a[[3]]), explanation = a[[4]])
        return(invisible())
      }
      if (fn == "setup_ncbi" && is.function(E$setup_ncbi)) walk(body(E$setup_ncbi))
    }
    for (i in seq_along(x)) if (!is_empty(x, i)) walk(x[[i]])
    invisible()
  }
  walk(body(E$main))
  out
}

# The script's BLAST lesson tells to be patient with NCBI's rules. When BLAST runs on
# this computer (step 2), the app says what happens instead.
TP_LESSON_NCBI_WAIT <- "^NCBI asks scripts to wait at least 10 seconds between searches"
tp_lessons_for_local_blast <- function(lessons) {
  lapply(lessons, function(l) {
    if (identical(l$type, "lesson") && any(grepl(TP_LESSON_NCBI_WAIT, l$paras)))
      l$paras[grepl(TP_LESSON_NCBI_WAIT, l$paras)] <- paste(
        "At NCBI, scripts must wait at least 10 seconds between searches, and every search waits in NCBI's public queue - at busy times for hours.",
        "With \"On this computer\" (step 2) TaxaPeak runs BLAST here instead: BLAST+, NCBI's own BLAST program, with NCBI's 16S type-strain database.",
        "No queue, seconds per search. Only the names of the hits are looked up at NCBI afterwards. Finished searches are saved either way.")
    l
  })
}

# ---- Results of a run ------------------------------------------------------------
TP_RESULT_FILE <- "TaxaPeak_results.rds"

# Load the results written by a run. Uses the .rds written by the app's runner;
# if the folder was produced by the plain script, reads its Excel file instead.
tp_load_results <- function(E, output_dir, rds = NULL) {
  output_dir <- tp_path(output_dir)
  # `rds` = the file our own run has just written (trusted). A .rds found in a folder may
  # come from anywhere, so it is read only where reading it is safe (see security.R).
  f <- rds %||% file.path(output_dir, TP_RESULT_FILE)
  if (file.exists(f) && (!is.null(rds) || tp_rds_is_safe_here())) {
    res <- tp_clean_results(tryCatch(readRDS(f), error = function(e) NULL), E)
    if (!is.null(res)) {
      res$source <- "app"
      res$output_dir <- output_dir
      return(tp_add_names(res))
    }
  }
  js_file <- file.path(output_dir, "pipeline_settings.json")
  if (!file.exists(js_file)) return(NULL)
  js <- tryCatch(jsonlite::fromJSON(js_file), error = function(e) NULL)
  if (!is.list(js)) return(NULL)
  prefix <- js$output_prefix
  if (!is.character(prefix) || length(prefix) != 1 || !grepl("^[A-Za-z0-9 ._-]{1,60}$", prefix)) prefix <- E$SETTINGS$output_prefix
  all <- list.files(output_dir, full.names = TRUE)
  xl <- all[startsWith(basename(all), paste0(prefix, "_Results")) & grepl("\\.xlsx$", all)]
  if (!length(xl)) return(NULL)
  xl <- xl[which.max(file.mtime(xl))]
  sheets <- openxlsx::getSheetNames(xl)
  rd <- function(s) {
    if (!s %in% sheets) return(NULL)
    d <- tryCatch(openxlsx::read.xlsx(xl, sheet = s), error = function(e) NULL)
    if (is.null(d) || identical(names(d), "Note")) NULL else d
  }
  pairs <- rd("Pair_QC"); files <- rd("Read_QC")
  if (is.null(pairs)) return(NULL)
  seqs <- rd("Sequences")
  pairs$Sequence <- if (!is.null(seqs)) seqs$Sequence[match(pairs$Sample_Key, seqs$Sample_Key)] else NA_character_
  pairs$Sequence[is.na(pairs$Sequence)] <- ""
  for (col in c("Forward_File", "Reverse_File", "Fail_Reason", "Note")) pairs[[col]][is.na(pairs[[col]])] <- ""
  res <- tp_clean_results(list(files = files, pairs = pairs, identification = rd("Identification"), hits = rd("BLAST_Hits"), settings = js), E)
  if (is.null(res)) return(NULL)
  in_dir <- res$settings$input_dir
  full <- function(folder, file) ifelse(nzchar(file), file.path(in_dir, folder, file), "")
  res$pairs$Forward_Path <- full(res$pairs$Folder, res$pairs$Forward_File)
  res$pairs$Reverse_Path <- full(res$pairs$Folder, res$pairs$Reverse_File)
  if (!is.null(res$files)) res$files$Full_Path <- file.path(in_dir, res$files$Folder, res$files$File)
  res$source <- "excel"
  res$output_dir <- output_dir
  tp_add_names(res)
}

# The files a run wrote, with a plain description of each
tp_output_files <- function(output_dir, prefix) {
  all <- list.files(output_dir, full.names = TRUE)
  all <- all[!dir.exists(all)]
  desc <- c("_Results" = "Excel report: names, QC, BLAST hits, settings (start here)",
            "_Identification" = "The names as a CSV table",
            "_sequences_passed" = "Final sequences (FASTA) - paste into BLAST or open in MEGA / UGENE",
            "_Taxonomy_PieCharts" = "Pie charts for every rank (PDF)",
            "_Group_Comparison" = "Stacked bars comparing your groups (PDF)",
            "_QC_Report" = "Quality plots: read lengths, trimming, merging (PDF)",
            "_Chromatogram_Review" = "Traces of the samples that deserve a look (PDF)",
            "_Methods" = "A methods paragraph written from this run (text)",
            "_TreePicture" = "Tree page: a picture you saved (PDF, PNG or TIFF)",
            "_Tree_names_groups" = "Tree page: the names, groups and colours of the tree (CSV)",
            "_Tree_alignment" = "Tree page: the aligned sequences (FASTA) - open in MEGA, UGENE or Jalview",
            "_Tree_identity_matrix" = "Tree page: percent identity of every pair (CSV)",
            "_Tree_methods" = "Tree page: a methods paragraph for the tree (text)",
            "_Tree_NJ" = "Tree page: the neighbor-joining tree (Newick) - open in MEGA, FigTree or iTOL",
            "_Tree_UPGMA" = "Tree page: the UPGMA tree (Newick) - open in MEGA, FigTree or iTOL",
            "_Tree_ML" = "Tree page: the maximum-likelihood tree (Newick) - open in MEGA, FigTree or iTOL",
            "_Tree" = "Tree page: phylogram, cladogram and alignment charts (PDF)",
            "_log" = "Everything the pipeline printed (text)",
            "pipeline_settings" = "The settings of this run (JSON)")
  keep <- (startsWith(basename(all), paste0(prefix, "_")) | basename(all) == "pipeline_settings.json") &
    vapply(all, tp_can_open, TRUE, root = output_dir)         # only what "Open" may open: documents, never programs
  all <- all[keep]
  if (!length(all)) return(NULL)
  which_desc <- vapply(basename(all), function(b) {
    hit <- which(vapply(names(desc), function(k) grepl(k, b, fixed = TRUE), TRUE))
    if (length(hit)) hit[1] else length(desc) + 1L
  }, 1L)
  what <- ifelse(which_desc <= length(desc), unname(desc)[pmin(which_desc, length(desc))], "")
  ord <- order(which_desc, basename(all))
  out <- data.frame(File = basename(all), What = what, Path = all,
                    Size_KB = round(file.size(all) / 1024), stringsAsFactors = FALSE)[ord, ]
  rownames(out) <- NULL
  out
}

# Open a file or folder with the computer's own program (Excel, PDF viewer ...)
tp_open <- function(path) {
  path <- normalizePath(path, mustWork = FALSE)
  if (!file.exists(path)) return(FALSE)
  tryCatch({
    if (.Platform$OS.type == "windows") shell.exec(path)
    else if (Sys.info()[["sysname"]] == "Darwin") system2("open", shQuote(path), wait = FALSE)
    else system2("xdg-open", shQuote(path), wait = FALSE, stdout = FALSE, stderr = FALSE)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
}

# A folder picker. On Windows a real dialog; elsewhere NULL (the path is typed).
tp_can_browse <- function() .Platform$OS.type == "windows"
tp_choose_folder <- function(start = "", caption = "Choose a folder") {
  if (!tp_can_browse()) return(NULL)
  start <- if (nzchar(start) && dir.exists(start)) normalizePath(start) else ""
  # a small PowerShell dialog that opens in front of the browser window
  ps <- paste0(
    "Add-Type -AssemblyName System.Windows.Forms; ",
    "$f = New-Object System.Windows.Forms.Form; $f.TopMost = $true; $f.ShowInTaskbar = $false; ",
    "$f.StartPosition = 'CenterScreen'; $f.Size = New-Object System.Drawing.Size(1,1); $f.Opacity = 0; $f.Show(); $f.Activate(); ",
    "$d = New-Object System.Windows.Forms.FolderBrowserDialog; ",
    "$d.Description = '", gsub("'", "''", caption), "'; ",
    if (nzchar(start)) paste0("$d.SelectedPath = '", gsub("'", "''", start), "'; ") else "",
    "[Console]::OutputEncoding = [Text.Encoding]::UTF8; ",
    "if ($d.ShowDialog($f) -eq 'OK') { Write-Output ('TP_OK:' + $d.SelectedPath) } else { Write-Output 'TP_CANCEL' }; $f.Close()")
  res <- tryCatch(suppressWarnings(system2("powershell", c("-NoProfile", "-STA", "-Command", shQuote(ps, type = "cmd")),
                                           stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  res <- trimws(res[nzchar(trimws(res))])
  if (any(res == "TP_CANCEL")) return(NULL)             # the student closed the dialog
  ok <- grep("^TP_OK:", res, value = TRUE)
  if (length(ok)) {
    Encoding(ok) <- "UTF-8"
    return(tp_path(sub("^TP_OK:", "", ok[length(ok)])))
  }
  # the dialog could not be shown: fall back to R's own dialog
  ans <- tryCatch(utils::choose.dir(default = start, caption = caption), error = function(e) NA)
  if (is.null(ans) || is.na(ans)) NULL else tp_path(ans)
}

# ---- What the app remembers between starts ---------------------------------------
tp_config_file <- function() {
  dir <- Sys.getenv("TAXAPEAK_CONFIG_DIR", "")
  if (!nzchar(dir)) dir <- tools::R_user_dir("TaxaPeak", "config")
  file.path(dir, "config.json")
}
tp_config_read <- function() {
  f <- tp_config_file()
  if (!file.exists(f)) return(list())
  tryCatch(jsonlite::fromJSON(f, simplifyVector = TRUE), error = function(e) list())
}
tp_config_write <- function(cfg) {
  f <- tp_config_file()
  tryCatch({
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    jsonlite::write_json(cfg, f, auto_unbox = TRUE, pretty = TRUE)
    TRUE
  }, error = function(e) FALSE, warning = function(w) FALSE)
}

# NCBI e-mail and key live in the personal .Renviron (as the script does it),
# never in the app folder - that folder gets copied and passed on.
tp_renviron_file <- function() {
  f <- Sys.getenv("TAXAPEAK_RENVIRON", "")
  if (nzchar(f)) f else path.expand("~/.Renviron")
}
tp_renviron_set <- function(values) {
  # only plain characters may be written: a value can never add a line of its own
  if (!all(vapply(values, tp_env_value_safe, TRUE)) || !all(grepl("^[A-Z_]+$", names(values)))) return(FALSE)
  f <- tp_renviron_file()
  lines <- if (file.exists(f)) readLines(f, warn = FALSE) else character(0)
  for (k in names(values)) {
    lines <- lines[!grepl(paste0("^\\s*", k, "\\s*="), lines)]
    if (nzchar(values[[k]])) lines <- c(lines, sprintf('%s="%s"', k, values[[k]]))
  }
  ok <- tryCatch({ writeLines(lines, f); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)
  if (ok) for (k in names(values)) {
    if (nzchar(values[[k]])) do.call(Sys.setenv, stats::setNames(list(values[[k]]), k)) else Sys.unsetenv(k)
  }
  ok
}
