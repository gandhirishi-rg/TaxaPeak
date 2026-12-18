# =============================================================================
#  TaxaPeak - what happens when a student clicks.
#
#  TP (made in app.R) holds what all browser tabs share: the pipeline's
#  functions (TP$E), the reads already loaded (TP$cache) and the current run
#  (TP$run). A run keeps going if the tab is closed; a new tab finds it again.
# =============================================================================

tp_server <- function(input, output, session) {
  # only a page of the app itself, on this computer, with the secret of this start (security.R)
  if (!tp_session_allowed(session)) {
    session$close()
    return(invisible())
  }
  E <- TP$E
  cfg <- tp_config_read()

  rv <- reactiveValues(
    scan_raw = NULL, scan_key = "", scan = NULL, scan_msg = NULL, scan_plain = NULL, scan_S = NULL, readings = NULL, name_msg = NULL,
    choice = list(), choice_v = 0, quality = NULL, choice_note = NULL, own = list(), own_n = 0, pair_msg = NULL,
    words = tp_pair_words_load(), structures = list(),
    custom_pattern = "", control_pattern = E$SETTINGS$control_pattern, pattern_msg = NULL,
    play_res = NULL, sweep = NULL,
    prog = NULL, view = NULL, run_final = "", run_msg = NULL,
    res = NULL, old_msg = NULL, tree = NULL,
    quiz = list(), ncbi_test = NULL, ncbi_saved = NULL, key_tick = 0)

  # ---------------------------------------------------------------- moving around
  go <- function(page) updateTabsetPanel(session, "page", selected = page)
  observeEvent(input$goto, go(input$goto))
  steps_done <- reactive({
    c(if (!is.null(files_used()) && any(files_used()$Status == "Used")) "files",
      if (!is.null(rv$play_res) && is.null(rv$play_res$error)) "settings",
      if (!is.null(rv$res)) c("run", "results"),
      if (!is.null(rv$tree) && is.null(rv$tree$error)) "tree")
  })
  observeEvent(input$page, {
    session$sendCustomMessage("tp-page", list(page = input$page, done = I(as.character(steps_done())), scroll = TRUE))
  })
  observe({
    session$sendCustomMessage("tp-page", list(page = isolate(input$page), done = I(as.character(steps_done())), scroll = FALSE))
  })

  # remember the folders of last time
  if (nzchar(cfg$input_dir %||% "") && dir.exists(cfg$input_dir)) updateTextInput(session, "input_dir", value = cfg$input_dir)
  if (nzchar(cfg$output_dir %||% "")) {
    updateTextInput(session, "output_dir", value = cfg$output_dir)
    if (dir.exists(cfg$output_dir)) updateTextInput(session, "old_results_dir", value = cfg$output_dir)
  }
  remember <- function(...) {
    new <- list(...)
    for (k in names(new)) cfg[[k]] <<- new[[k]]
    tp_config_write(cfg)
  }

  # ---------------------------------------------------------------- Start page
  ncbi <- reactive({
    rv$key_tick
    email <- trimws(input$ncbi_email %||% "")
    typed <- trimws(input$ncbi_key %||% "")
    list(email = if (tp_valid_email(email)) email else "",
         key = if (tp_valid_key(typed)) typed else Sys.getenv("NCBI_API_KEY", ""))
  })
  output$ncbi_key_state <- renderUI({
    rv$key_tick
    if (nzchar(Sys.getenv("NCBI_API_KEY", "")))
      div(class = "tp-hint", style = "margin: -8px 0 10px;", span(class = "tp-ok", HTML("&#10003; A key is saved.")), " ",
          actionLink("forget_key", "Forget it"))
  })
  observeEvent(input$forget_key, {
    tp_renviron_set(list(NCBI_API_KEY = ""))
    Sys.unsetenv("NCBI_API_KEY")
    rv$key_tick <- rv$key_tick + 1
    rv$ncbi_saved <- span(class = "tp-ok", HTML("&#10003; The key was removed"))
  })

  output$start_checks <- renderUI({
    mark <- function(tone, sym, ...) tags$li(span(class = paste("tp-mark", tone), HTML(sym)), span(...))
    ok <- function(...) mark("tp-ok", "&#10003;", ...)
    warn <- function(...) mark("tp-warn", "!", ...)
    id <- ncbi()
    tags$ul(class = "tp-checks",
            ok(sprintf("R %s is running", getRversion())),
            ok(sprintf("All %d R packages are installed", length(tp_required_packages()))),
            ok("The pipeline (Sanger_Pipeline.R v2.2) is loaded"),
            if (isTRUE(TP$integrity$ok)) ok(sprintf("The program files are unchanged (%d files match their checksums)", TP$integrity$n))
            else if (identical(TP$integrity$ok, FALSE)) warn(tags$b("Some program files differ from the delivered ones: "),
                                                              paste(utils::head(c(TP$integrity$changed, TP$integrity$missing), 6), collapse = ", "),
                                                              ". If you did not change them yourself, get a fresh copy of TaxaPeak.")
            else NULL,
            if (!length(tp_tree_missing())) ok("The tree packages are installed (ape, phangorn, DECIPHER)")
            else warn("The tree packages are missing (", paste(tp_tree_missing(), collapse = ", "), "). Everything else works; for the Tree page run Setup_TaxaPeak.bat again."),
            if (tp_valid_email(id$email)) ok("NCBI e-mail: ", tags$b(id$email))
            else warn("No e-mail for NCBI yet. You need one before you BLAST (fill it in on the right)."),
            if (nzchar(id$key)) ok("NCBI API key is set") else
              mark("tp-muted", "&#8211;", "No NCBI API key (optional - everything works without it)"))
  })

  observeEvent(input$test_ncbi, {
    url <- if (tp_testing()) Sys.getenv("TAXAPEAK_TEST_BLAST_URL") else "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
    t0 <- Sys.time()
    res <- withProgress(message = "Asking NCBI ...", value = 0.5,
                        tryCatch(httr::GET(url, httr::timeout(12)), error = function(e) e))
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    rv$ncbi_test <- if (inherits(res, "error")) {
      list(tone = "warn", text = paste0("NCBI did not answer (", conditionMessage(res), "). Check the internet connection or the university proxy. ",
                                        "The quality check and BLAST on this computer work without the internet; BLAST at NCBI and the look-up of the names need it."))
    } else if (httr::status_code(res) >= 400) {
      list(tone = "warn", text = sprintf("NCBI answered with an error (HTTP %d). Try again in a few minutes.", httr::status_code(res)))
    } else list(tone = "ok", text = sprintf("NCBI answered in %.1f seconds. BLAST at NCBI and the look-up of the names can run.", secs))
  })
  output$ncbi_test_result <- renderUI({
    if (is.null(rv$ncbi_test)) return(NULL)
    div(style = "margin-top: 12px;", tp_banner(rv$ncbi_test$text, tone = rv$ncbi_test$tone))
  })

  observeEvent(input$save_ncbi, {
    email <- trimws(input$ncbi_email %||% "")
    typed <- trimws(input$ncbi_key %||% "")
    if (nzchar(email) && !tp_valid_email(email)) {
      rv$ncbi_saved <- span(class = "tp-bad", "This does not look like an e-mail address.")
      return()
    }
    if (nzchar(typed) && !tp_valid_key(typed)) {
      rv$ncbi_saved <- span(class = "tp-bad", "This does not look like an NCBI API key (letters and digits only, no spaces).")
      return()
    }
    key <- if (nzchar(typed)) typed else Sys.getenv("NCBI_API_KEY", "")
    if (isTRUE(input$ncbi_remember)) {
      ok <- tp_renviron_set(list(NCBI_EMAIL = email, NCBI_API_KEY = key))
      rv$ncbi_saved <- if (ok) span(class = "tp-ok", HTML("&#10003; Saved on this computer")) else
        span(class = "tp-warn", "Could not write your .Renviron file - it is kept for this session only.")
    } else {
      rv$ncbi_saved <- span(class = "tp-ok", HTML("&#10003; Kept until you close TaxaPeak"))
    }
    # in both cases it is used for this session; the key leaves the page again
    if (nzchar(email)) Sys.setenv(NCBI_EMAIL = email) else Sys.unsetenv("NCBI_EMAIL")
    if (nzchar(key)) Sys.setenv(NCBI_API_KEY = key)
    updateTextInput(session, "ncbi_key", value = "")
    rv$key_tick <- rv$key_tick + 1
  })
  output$ncbi_saved <- renderUI(rv$ncbi_saved)

  # ---------------------------------------------------------------- Files page
  observeEvent(input$browse_in, {
    p <- tp_choose_folder(tp_path(input$input_dir), "Folder with your .ab1 files")
    if (!is.null(p)) updateTextInput(session, "input_dir", value = p)
  })
  observeEvent(input$browse_out, {
    p <- tp_choose_folder(tp_path(input$output_dir), "Folder for the results")
    if (!is.null(p)) updateTextInput(session, "output_dir", value = p)
  })
  observeEvent(input$browse_old, {
    p <- tp_choose_folder(tp_path(input$old_results_dir), "Results folder of an earlier run")
    if (!is.null(p)) updateTextInput(session, "old_results_dir", value = p)
  })

  # the settings that decide how file names are understood
  file_settings <- reactive({
    S <- E$SETTINGS
    S$input_dir <- tp_path(input$input_dir)
    S$remove_duplicates <- !isFALSE(input$opt_dupes)
    S$group_level <- if (isFALSE(input$opt_groups)) 0L else 1L
    S$pair_within <- tp_pick(input$opt_pair, c("folder", "all"), "folder")
    S$control_pattern <- rv$control_pattern
    S$custom_pattern <- ""        # names that are not understood are paired by ticking them (Make pairs yourself)
    S
  })

  do_scan <- function(read_disk = TRUE) {
    S <- file_settings()
    if (!nzchar(S$input_dir)) {
      rv$scan_msg <- list(tone = "warn", text = "Type or paste the folder with your .ab1 files first.")
      return(invisible())
    }
    if (!dir.exists(S$input_dir)) {
      rv$scan <- NULL; rv$scan_raw <- NULL; rv$scan_plain <- NULL; rv$readings <- NULL
      rv$scan_msg <- list(tone = "bad", text = paste0("This folder does not exist: ", S$input_dir,
                                                       ". Copy the path from the address bar of File Explorer."))
      return(invisible())
    }
    key <- paste(S$input_dir, S$group_level)
    res <- withProgress(message = "Looking at your files ...", value = 0.4, {
      if (read_disk || !identical(key, rv$scan_key)) {
        rv$scan_raw <- E$scan_input(S)
        if (!identical(sub(" \\d+$", "", key), sub(" \\d+$", "", rv$scan_key))) rm(list = ls(TP$cache), envir = TP$cache)
        rv$scan_key <- key
      }
      if (is.null(rv$scan_raw)) NULL else tryCatch(tp_scan(E, S, raw = rv$scan_raw), error = function(e) e)
    })
    rv$play_res <- NULL; rv$sweep <- NULL
    if (is.null(res)) {
      rv$scan <- NULL; rv$scan_plain <- NULL; rv$readings <- NULL
      rv$scan_msg <- list(tone = "bad", text = "No .ab1 files were found in this folder (sub-folders were searched too).")
      return(invisible())
    }
    if (inherits(res, "error")) {
      rv$scan <- NULL; rv$scan_plain <- NULL; rv$readings <- NULL
      rv$scan_msg <- list(tone = "bad", text = paste("The file names could not be read with these options:", conditionMessage(res)))
      return(invisible())
    }
    rv$choice_note <- if (!tp_choice_is_default(rv$choice, rv$own) || !is.null(rv$readings))
      "Your own choice of reads, the pairs you made and TaxaPeak's reading of names were reset, because the files were looked at again. Choose again below." else NULL
    rv$choice <- list(); rv$own <- list(); rv$pair_msg <- NULL; rv$quality <- NULL; rv$choice_v <- rv$choice_v + 1
    rv$readings <- NULL; rv$name_msg <- NULL
    rv$scan_plain <- res; rv$scan_S <- S
    rv$scan <- res
    s <- tp_scan_summary(res)
    rv$scan_msg <- if (s$used == 0) {
      list(tone = "bad", text = "None of the file names were understood, so TaxaPeak could not pair them. Tick the forward and reverse read of each sample in 'Make pairs yourself' below.")
    } else if (s$unrecognised > 0) {
      list(tone = "warn", text = sprintf("%d file name(s) were not understood. To use those reads, tick them in 'Make pairs yourself' below.", s$unrecognised))
    } else {
      list(tone = "ok", text = sprintf("Found %d samples in %d .ab1 files. Check a few rows of the table: is the sample number right?", s$samples, s$files))
    }
    if (!nzchar(tp_path(isolate(input$output_dir))))
      updateTextInput(session, "output_dir", value = file.path(dirname(S$input_dir), "Output"))
    remember(input_dir = S$input_dir)
    invisible()
  }
  observeEvent(input$scan, do_scan(TRUE))
  observeEvent(list(input$opt_dupes, input$opt_groups, input$opt_pair), {
    if (!is.null(rv$scan_raw)) do_scan(FALSE)
  }, ignoreInit = TRUE)

  observeEvent(input$apply_patterns, {
    ctrl <- trimws(input$control_pattern %||% "")
    if (nzchar(ctrl) && inherits(tryCatch(grepl(ctrl, "x"), error = function(e) e), "error")) {
      rv$pattern_msg <- span(class = "tp-bad", "The pattern for negative controls is not a valid regular expression.")
      return()
    }
    rv$control_pattern <- if (nzchar(ctrl)) ctrl else E$SETTINGS$control_pattern
    rv$pattern_msg <- span(class = "tp-ok", HTML("&#10003; Applied"))
    if (!is.null(rv$scan_raw)) do_scan(FALSE)
  })
  output$pattern_message <- renderUI(rv$pattern_msg)

  output$scan_message <- renderUI({
    if (is.null(rv$scan_msg)) return(NULL)
    div(style = "margin-top: 12px;", tp_banner(rv$scan_msg$text, tone = rv$scan_msg$tone))
  })
  output$scan_tiles <- renderUI({
    if (is.null(rv$scan)) return(NULL)
    s <- tp_scan_summary(files_used())
    div(class = "tp-tiles four",
        tp_tile(s$files, ".ab1 files found"),
        tp_tile(s$samples, "samples", "good"),
        tp_tile(s$paired, "with forward + reverse", if (s$paired > 0) "good" else "warn"),
        tp_tile(s$f_only + s$r_only, "with one read only", if (s$f_only + s$r_only > 0) "warn" else ""),
        tp_tile(s$duplicates, "duplicate copies skipped", if (s$duplicates > 0) "info" else ""),
        tp_tile(s$controls, "negative controls", if (s$controls > 0) "info" else ""),
        tp_tile(s$unrecognised, "names not understood", if (s$unrecognised > 0) "bad" else ""),
        tp_tile(if (length(s$groups) > 1) length(s$groups) else "-", "groups to compare", if (length(s$groups) > 1) "info" else ""))
  })
  output$scan_table_card <- renderUI({
    if (is.null(rv$scan)) return(NULL)
    s <- tp_scan_summary(rv$scan)
    tp_card(title = "How TaxaPeak understood your file names",
            sub = if (length(s$groups) > 1) paste("Groups (top-level folders):", paste(s$groups, collapse = "  |  ")) else NULL,
            DT::DTOutput("scan_table"))
  })
  output$scan_table <- DT::renderDT({
    req(rv$scan)
    DT::datatable(tp_scan_table(files_used()), rownames = FALSE, escape = FALSE, selection = "none", class = "hover",
                  options = list(pageLength = 8, lengthChange = FALSE, scrollX = TRUE, order = list()))
  })


  # ---------------------------------------------------------------- how the names were read
  # Every folder read by TaxaPeak and checked against the pipeline's reading (code/pairs.R).
  # Computed once per scan (and again when TaxaPeak has learned words from a pair you made).
  name_check <- reactive({
    req(rv$scan_plain, rv$scan_S)
    S <- rv$scan_S
    withProgress(message = "Reading the file names folder by folder ...", value = 0.5,
                 tryCatch(tp_name_check(rv$scan_plain, rv$words, S$pair_within, S$control_pattern), error = function(e) NULL))
  })
  output$name_card <- renderUI({
    if (is.null(rv$scan_plain)) return(NULL)
    tagList(tp_name_card(name_check(), applied = unique(rv$readings$place)), rv$name_msg)
  })
  observeEvent(input$name_reading, {
    req(rv$scan_plain)
    v <- input$name_reading
    if (!is.list(v)) return()
    what <- tp_pick(v$what, c("use", "undo"), "")
    ck <- name_check()
    if (!nzchar(what) || is.null(ck) || is.null(ck$places)) return()
    if (identical(what, "undo")) {
      if (is.null(rv$readings)) return()
      rv$readings <- NULL
      msg <- "Back to the pipeline's reading of the names."
    } else {
      better <- which(ck$places$better)
      k <- as.character(v$k %||% "")[1]
      sel <- if (identical(k, "all")) ck$places$place[better] else {
        i <- suppressWarnings(as.integer(k))
        if (length(i) != 1 || is.na(i) || i < 1 || i > length(better)) return()
        ck$places$place[better[i]]
      }
      new <- ck$readings[ck$readings$place %in% sel, , drop = FALSE]
      if (!nrow(new)) return()
      old <- rv$readings
      rv$readings <- rbind(if (!is.null(old)) old[!old$Rel_Path %in% new$Rel_Path, , drop = FALSE], new)
      msg <- sprintf("TaxaPeak's reading is now used for %d read%s.", nrow(new), if (nrow(new) == 1) "" else "s")
    }
    rv$scan <- tp_apply_readings(rv$scan_plain, rv$readings, rv$scan_S$pair_within)
    rv$choice_note <- if (!tp_choice_is_default(rv$choice, rv$own))
      "Your own choice of reads and the pairs you made were reset, because the samples changed. Choose again below." else NULL
    rv$choice <- list(); rv$own <- list(); rv$pair_msg <- NULL
    rv$name_msg <- tp_banner(msg, tone = "ok")
    choice_changed()
  })

  # ---------------------------------------------------------------- your own choice of reads
  # rv$choice: list(<pair key> = list(F = "auto" | "none" | <Rel_Path>, R = ..., use = TRUE/FALSE))
  # rv$own:    the pairs you made by ticking reads (extra samples, keys "own||<n>")
  # rv$words, rv$structures: what TaxaPeak has learned about your file names (code/pairs.R)
  choice_rows <- reactive({ req(rv$scan); tp_choice_rows(rv$scan, rv$own) })
  choice_res <- reactive({
    if (is.null(rv$scan) || (tp_choice_is_default(rv$choice, rv$own) && !tp_has_readings(rv$scan))) NULL else
      tp_choice_resolve(rv$scan, rv$choice, rv$own)
  })
  # the files as the run and "Try your numbers" will use them
  files_used <- reactive({
    if (is.null(rv$scan)) return(NULL)
    r <- choice_res()
    if (is.null(r)) rv$scan else tp_choice_apply(rv$scan, r)
  })
  choice_changed <- function() {
    rv$choice_v <- rv$choice_v + 1
    rv$play_res <- NULL; rv$sweep <- NULL
  }
  # reads you placed yourself (pairs you made, dropdowns you changed)
  placed_reads <- function(choice = rv$choice, own = rv$own) {
    r <- tp_choice_resolve(rv$scan, choice, own)
    r$assign$Rel_Path[r$assign$How == "your choice"]
  }
  # the sequence check of every sample - only once the traces have been read
  sample_checks <- function(choice = rv$choice, own = rv$own, on_progress = NULL) {
    if (is.null(rv$quality) || is.null(rv$scan)) return(NULL)
    f <- rv$scan
    S <- isolate(current_settings())
    a <- tp_choice_resolve(f, choice, own)$assign
    good <- rv$quality$Good[match(a$Rel_Path, rv$quality$Rel_Path)]
    good[is.na(good)] <- -1
    keys <- unique(a$Key)
    out <- list()
    for (n in seq_along(keys)) {
      i <- which(a$Key == keys[n])
      fi <- i[a$Direction[i] == "F"]; ri <- i[a$Direction[i] == "R"]
      if (length(fi) && length(ri)) {
        fi <- fi[which.max(good[fi])]; ri <- ri[which.max(good[ri])]
        out[[keys[n]]] <- tp_pair_check(E, f$Full_Path[match(a$Rel_Path[fi], f$Rel_Path)],
                                        f$Full_Path[match(a$Rel_Path[ri], f$Rel_Path)], S, TP$cache)
      }
      if (!is.null(on_progress)) on_progress(n, length(keys))
    }
    out
  }
  send_rows <- function(choice = rv$choice, own = rv$own) {
    session$sendCustomMessage("tp-choice-rows", tp_choice_rows_info(rv$scan, choice, rv$quality, own, sample_checks(choice, own)))
  }

  # ---- Make pairs yourself: every read with a tick box, and suggested pairs
  output$pair_card <- renderUI({
    if (is.null(rv$scan) || !length(tp_pair_free(rv$scan))) return(NULL)
    rv$choice_v
    lst <- isolate({
      rows <- tp_choice_rows(rv$scan, rv$own)
      shown <- stats::setNames(tp_unique_names(rows$Sample_ID, rows$Folder), rows$Key)
      where <- tp_choice_where(rv$scan, tp_choice_resolve(rv$scan, rv$choice, rv$own), rows, unname(shown))
      tp_pair_list(rv$scan, where, rv$quality, placed_reads(), shown, name_check()$own_reads)
    })
    tp_card(title = "Make pairs yourself",
            sub = paste("Tick the forward and the reverse read of one sample, give the sample a name and click \"Pair the ticked reads\".",
                        "The pair moves into the table below and goes on to the run, and its reads leave this list.",
                        "Tick one read to make a sample of a single read. TaxaPeak learns from the pairs you make and suggests more."),
            uiOutput("pair_suggest"),
            div(class = "tp-row", style = "margin-bottom: 8px;",
                div(class = "tp-grow", tags$input(type = "search", id = "pair_find", class = "form-control", placeholder = "Find a read (file name, folder or sample) ...",
                                                  `aria-label` = "Find a read")),
                actionButton("choice_quality", if (is.null(isolate(rv$quality))) "Read every trace (quality + pair check)" else "Read the traces again",
                             class = "tp-btn-ghost")),
            lst,
            uiOutput("pair_builder"))
  })

  # reads that are in no sample now: the ones suggestions are made from
  pair_candidates <- reactive({
    req(rv$scan)
    free <- tp_pair_free(rv$scan)
    free[!rv$scan$Rel_Path[free] %in% tp_choice_resolve(rv$scan, rv$choice, rv$own)$assign$Rel_Path]
  })
  pair_suggestions <- reactive({
    req(rv$scan)
    tp_pair_suggest(rv$scan, pair_candidates(), rv$words, rv$structures, (rv$scan_S %||% file_settings())$pair_within,
                    taken_names = choice_rows()$Sample_ID)
  })
  output$pair_suggest <- renderUI({
    req(rv$scan)
    sug <- pair_suggestions()
    checks <- if (!is.null(rv$quality) && nrow(sug)) {
      S <- isolate(current_settings())
      lapply(seq_len(nrow(sug)), function(i) if (is.na(sug$F[i]) || is.na(sug$R[i])) NULL else
        tp_pair_check(E, rv$scan$Full_Path[sug$F[i]], rv$scan$Full_Path[sug$R[i]], S, TP$cache))
    }
    tp_pair_suggest_box(rv$scan, sug, checks, rv$words)
  })

  # make one pair (from ticks or a suggestion); returns its name or "" with rv$pair_msg set
  add_own_pair <- function(rF, rR, home, name, own, choice) {
    f <- rv$scan
    key <- sprintf("own||%d", rv$own_n + 1)
    own[[key]] <- list(Key = key, Sample_ID = name, Group = f$Group[home], Run = f$Run[home], Folder = f$Folder[home])
    choice[[key]] <- list(F = rF, R = rR, use = TRUE)
    rv$own_n <- rv$own_n + 1
    list(own = own, choice = choice)
  }

  observeEvent(input$pair_accept, {
    sug <- pair_suggestions()
    if (!nrow(sug)) return()
    v <- as.character(input$pair_accept %||% "")[1]
    idx <- if (identical(v, "all")) seq_len(nrow(sug)) else if (identical(v, "pairs")) which(!is.na(sug$F) & !is.na(sug$R)) else {
      i <- suppressWarnings(as.integer(v))
      if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(sug)) return()
      i
    }
    f <- rv$scan; S <- file_settings()
    own <- rv$own; ch <- rv$choice; made <- character(0)
    for (i in idx) {
      home <- if (is.na(sug$F[i])) sug$R[i] else sug$F[i]
      name <- tp_pair_usable_name(sug$Name[i], f$Folder[home], f$Group[home], tp_choice_rows(f, own), S)
      if (is.na(name)) next
      x <- add_own_pair(if (is.na(sug$F[i])) "none" else f$Rel_Path[sug$F[i]], if (is.na(sug$R[i])) "none" else f$Rel_Path[sug$R[i]],
                        home, name, own, ch)
      own <- x$own; ch <- x$choice; made <- c(made, name)
    }
    rv$own <- own; rv$choice <- ch
    rv$pair_msg <- tp_banner(sprintf("%d suggested sample%s added to the table below: %s.", length(made), if (length(made) == 1) "" else "s",
                                     paste(utils::head(made, 8), collapse = ", ")), if (length(made) > 8) " ..." else "", tone = "ok")
    choice_changed()
  })

  observeEvent(input$pair_forget, {
    rv$words <- character(0); rv$structures <- list()
    tp_pair_words_save(character(0))
    rv$pair_msg <- tp_banner("TaxaPeak has forgotten what it learned from your pairs.", tone = "info")
  })

  # the reads ticked on the page (row numbers of the file table) - only reads that may be ticked count
  pair_ticks <- reactive({
    req(rv$scan)
    t <- suppressWarnings(as.integer(unlist(input$pair_ticks)))
    t <- unique(t[!is.na(t)])
    t[t %in% tp_pair_free(rv$scan)]
  })
  observeEvent(input$pair_ticks, if (length(pair_ticks())) rv$pair_msg <- NULL)
  # where the ticked reads are now, and the samples that would have no read left without them
  tick_places <- function(t) {
    a <- tp_choice_resolve(rv$scan, rv$choice, rv$own)$assign
    rel <- rv$scan$Rel_Path[t]
    keys <- unique(a$Key[a$Rel_Path %in% rel])
    list(assign = a, keys = keys,
         emptied = keys[vapply(keys, function(k) all(a$Rel_Path[a$Key == k] %in% rel), TRUE)])
  }

  output$pair_builder <- renderUI({
    req(rv$scan)
    t <- pair_ticks(); f <- rv$scan
    box <- function(...) div(class = "tp-pair-builder", ...)
    if (!length(t)) return(box(div(class = "tp-help", style = "margin: 0;", "Nothing ticked yet."), rv$pair_msg))
    if (length(t) > 2) return(box(tp_banner("Tick two reads (the forward and the reverse of one sample), or one read - not more.", tone = "warn")))
    tp_now <- isolate(tick_places(t)); rows_now <- isolate(choice_rows())
    # a sample whose reads are all ticked gives its name to the new one
    name <- tp_pair_suggest_name(f, t, rows_now[!rows_now$Key %in% tp_now$emptied, , drop = FALSE], isolate(file_settings()))
    only <- if (length(t) == 1 && length(tp_now$keys) == 1 && sum(tp_now$assign$Key == tp_now$keys) == 2) {
      k <- tp_now$keys
      div(class = "tp-only-this",
          span(sprintf("This read is now part of sample %s. To use it alone for that sample (the other read left out): ",
                       rows_now$Sample_ID[match(k, rows_now$Key)])),
          actionButton("pair_only", sprintf("Use only this read for sample %s", rows_now$Sample_ID[match(k, rows_now$Key)]), class = "tp-btn-ghost tp-btn-small"),
          div(class = "tp-muted", "Or make a new sample of it below."))
    }
    pick <- if (length(t) == 2) {
      d <- f$Direction[t]
      wd <- vapply(f$File[t], function(x) { v <- tp_pair_read_view(x, isolate(rv$words), isolate(rv$structures)); v$dir %||% NA_character_ }, "")
      fwd <- if (sum(d %in% "F") == 1 && sum(d %in% "R") == 1) t[d %in% "F"] else
             if (sum(wd %in% "F") == 1 && sum(wd %in% "R") == 1) t[wd %in% "F"] else t[1]
      radioButtons("pair_fwd", "Which one is the forward read? The other one is the reverse read.", width = "100%",
                   choiceNames = as.list(f$File[t]), choiceValues = as.list(as.character(t)), selected = as.character(fwd))
    } else radioButtons("pair_dir", paste(f$File[t], "is the"), c("forward read" = "F", "reverse read" = "R"), inline = TRUE,
                        selected = if (identical(f$Direction[t], "R")) "R" else "F")
    box(tags$b(sprintf("Ticked: %d read%s", length(t), if (length(t) == 1) "" else "s")),
        only,
        pick,
        div(class = "tp-row",
            div(class = "tp-grow", textInput("pair_name", "Name of the sample", value = name, width = "100%")),
            actionButton("pair_make", if (length(t) == 2) "Pair the ticked reads" else "Make a sample of this read", class = "tp-btn")),
        rv$pair_msg)
  })

  observeEvent(input$pair_make, {
    f <- rv$scan; t <- pair_ticks()
    if (is.null(f) || !length(t) || length(t) > 2) return()
    S <- file_settings()
    if (length(t) == 2) {
      fw <- suppressWarnings(as.integer(input$pair_fwd %||% NA))
      if (is.na(fw) || !fw %in% t) fw <- t[1]
      rF <- f$Rel_Path[fw]; rR <- f$Rel_Path[setdiff(t, fw)]; home <- fw
    } else {
      d <- tp_pick(input$pair_dir, c("F", "R"), "F")
      rF <- if (d == "F") f$Rel_Path[t] else "none"; rR <- if (d == "R") f$Rel_Path[t] else "none"; home <- t
    }
    rows <- tp_choice_rows(f, rv$own)
    name <- tp_pair_clean_name(input$pair_name)
    tk <- tick_places(t)
    problem <- tp_pair_name_problem(name, f$Folder[home], f$Group[home], rows[!rows$Key %in% tk$emptied, , drop = FALSE], S)
    if (!nzchar(problem)) {                 # a read you already chose for another sample is taken out there first
      r <- tp_choice_resolve(f, rv$choice, rv$own)
      mine <- r$assign[r$assign$How == "your choice" & r$assign$Rel_Path %in% f$Rel_Path[t], , drop = FALSE]
      if (nrow(mine)) problem <- sprintf("%s is already your choice for sample %s. Take it out there first (dropdown back to Automatic or None, or delete that pair).",
                                         basename(mine$Rel_Path[1]), rows$Sample_ID[match(mine$Key[1], rows$Key)])
    }
    if (nzchar(problem)) { rv$pair_msg <- tp_banner(problem, tone = "bad"); return() }
    own0 <- rv$own; ch0 <- rv$choice
    # a pair you made earlier that keeps no read and has this name is replaced by the new one
    for (k in intersect(tk$emptied, names(own0))) if (tolower(own0[[k]]$Sample_ID) == tolower(name)) { own0[[k]] <- NULL; ch0[[k]] <- NULL }
    x <- add_own_pair(rF, rR, home, name, own0, ch0)
    rv$own <- x$own; rv$choice <- x$choice
    learned_txt <- ""
    if (length(t) == 2) {                   # learn from it: the direction words and the shape of the names
      L <- tp_pair_learn(f$File[fw], f$File[setdiff(t, fw)], name, rv$words)
      if (!is.null(L)) {
        new_words <- L$words[is.na(tp_word_dir(names(L$words))) | tp_word_dir(names(L$words)) != L$words]
        if (length(new_words)) {
          rv$words <- tp_pair_words_clean(c(rv$words, new_words)); tp_pair_words_save(rv$words)
          learned_txt <- sprintf(" TaxaPeak learned that %s means forward and %s means reverse.", names(L$words)[1], names(L$words)[2])
        }
        if (!any(vapply(rv$structures, identical, TRUE, L$structure))) rv$structures <- c(rv$structures, list(L$structure))
      }
    }
    rv$pair_msg <- tp_banner(paste0(sprintf("Sample %s is now in the table below and goes on to the run.", name), learned_txt), tone = "ok")
    session$sendCustomMessage("tp-pair-clear", TRUE)
    choice_changed()
  })

  # one read of a sample alone: the sample keeps this read and leaves out the other one
  observeEvent(input$pair_only, {
    f <- rv$scan; t <- pair_ticks()
    if (is.null(f) || length(t) != 1) return()
    tk <- tick_places(t)
    if (length(tk$keys) != 1) return()
    k <- tk$keys; a <- tk$assign
    if (sum(a$Key == k) != 2) return()
    d <- a$Direction[a$Rel_Path == f$Rel_Path[t]][1]
    e <- tp_choice_entry(rv$choice, k)
    e[[setdiff(c("F", "R"), d)]] <- "none"
    ch <- rv$choice; ch[[k]] <- e; rv$choice <- ch
    rows <- choice_rows()
    rv$pair_msg <- tp_banner(sprintf("Sample %s now uses only %s (%s read).", rows$Sample_ID[match(k, rows$Key)], f$File[t],
                                     if (d == "F") "forward" else "reverse"), tone = "ok")
    session$sendCustomMessage("tp-pair-clear", TRUE)
    choice_changed()
  })

  # ---- Forward and reverse read of each sample
  output$choice_card <- renderUI({
    if (is.null(rv$scan) || !nrow(choice_rows())) return(NULL)
    rv$choice_v
    tp_card(title = "Forward and reverse read of each sample",
            sub = paste("TaxaPeak paired the reads by their file names (\"Automatic\"); pairs you made above are at the end.",
                        "To use other reads, choose them here: for example the better of two injections, or a forward and reverse that were swapped.",
                        "\"Do F and R match?\" aligns the two reads of each sample (after \"Read every trace\" above, with your numbers from step 2).",
                        "The consensus of these reads is what goes on to BLAST."),
            div(class = "tp-row", style = "margin-bottom: 12px;",
                div(class = "tp-grow", tags$input(type = "search", id = "choice_find", class = "form-control", placeholder = "Find a sample ...",
                                                  `aria-label` = "Find a sample")),
                actionButton("choice_reset", "All back to automatic", class = "tp-btn-ghost")),
            isolate(tp_choice_table(rv$scan, rv$choice, rv$quality, rv$own, sample_checks())),
            uiOutput("choice_summary"))
  })

  output$choice_summary <- renderUI({
    req(rv$scan)
    r <- choice_res()
    note <- if (!is.null(rv$choice_note)) tp_banner(rv$choice_note, tone = "warn")
    if (is.null(r)) return(div(style = "margin-top: 12px;", note,
                               div(class = "tp-help", "All samples are paired automatically by their file names.")))
    keys <- names(rv$choice)
    changed <- sum(vapply(keys, function(k) { e <- rv$choice[[k]]
      !tp_is_own(k) && !isFALSE(e$use) && !(identical(e$F %||% "auto", "auto") && identical(e$R %||% "auto", "auto")) }, TRUE))
    made <- sum(vapply(names(rv$own), function(k) !isFALSE(rv$choice[[k]]$use), TRUE))
    div(style = "margin-top: 12px;", note,
        if (length(r$problems)) tp_banner(tags$b("Please fix before the run: "), tags$ul(lapply(r$problems, tags$li)), tone = "bad"),
        tp_banner(sprintf("Your own choice is used: %d pair%s you made, %d sample%s with reads you changed, %d left out%s. The rest stay automatic.",
                          made, if (made == 1) "" else "s", changed, if (changed == 1) "" else "s", length(r$left_out),
                          if (length(r$empty)) sprintf(", %d without any read of their own (not run)", length(r$empty)) else ""),
                  tone = if (length(r$problems)) "warn" else "info"))
  })

  # one dropdown or tick box changed on the page: {row, what, value} - checked against the files before it is kept
  observeEvent(input$read_choice, {
    ch <- input$read_choice
    rows <- choice_rows()
    i <- suppressWarnings(as.integer(ch$row %||% NA))
    what <- tp_pick(ch$what, c("F", "R", "use"), "")
    if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(rows) || !nzchar(what)) return()
    row <- rows[i, ]
    e <- tp_choice_entry(rv$choice, row$Key)
    v <- as.character(ch$value %||% "")[1]
    if (what == "use") e$use <- identical(v, "yes") else {
      if (v %in% c("auto", "none") && !(v == "auto" && tp_is_own(row$Key))) e[[what]] <- v else {
        j <- suppressWarnings(as.integer(sub("^c", "", v)))
        if (!grepl("^c[0-9]+$", v) || !j %in% tp_choice_offer(rv$scan, row, e)) return()   # only reads offered for this sample
        e[[what]] <- rv$scan$Rel_Path[j]
      }
    }
    ch2 <- rv$choice; ch2[[row$Key]] <- e
    rv$choice <- ch2
    # a read moved to another sample changes that sample too: the page gets every row's state again
    send_rows(ch2, rv$own)
    rv$play_res <- NULL; rv$sweep <- NULL
  })

  observeEvent(input$choice_remove, {
    rows <- choice_rows()
    i <- suppressWarnings(as.integer(input$choice_remove))
    if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(rows) || !tp_is_own(rows$Key[i])) return()
    k <- rows$Key[i]
    own <- rv$own; own[[k]] <- NULL; ch <- rv$choice; ch[[k]] <- NULL
    rv$own <- own; rv$choice <- ch
    rv$pair_msg <- tp_banner(sprintf("The pair %s was deleted; its reads are back where they were.", rows$Sample_ID[i]), tone = "info")
    choice_changed()
  })

  # a new name for a pair you made: {row, name}
  observeEvent(input$choice_rename, {
    x <- input$choice_rename
    rows <- choice_rows()
    i <- suppressWarnings(as.integer(x$row %||% NA))
    if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(rows) || !tp_is_own(rows$Key[i])) return()
    name <- tp_pair_clean_name(as.character(x$name %||% "")[1])
    empty <- tp_choice_resolve(rv$scan, rv$choice, rv$own)$empty          # samples without a read of their own keep no name
    others <- rows[-i, , drop = FALSE]
    problem <- tp_pair_name_problem(name, rows$Folder[i], rows$Group[i], others[!others$Key %in% empty, , drop = FALSE], file_settings())
    if (nzchar(problem)) { session$sendCustomMessage("tp-rename-error", list(row = i, text = problem)); return() }
    own <- rv$own; own[[rows$Key[i]]]$Sample_ID <- name; rv$own <- own
    rv$pair_msg <- tp_banner(sprintf("The pair %s is now called %s.", rows$Sample_ID[i], name), tone = "ok")
    choice_changed()
  })

  observeEvent(input$choice_reset, {
    rv$choice <- list(); rv$own <- list(); rv$choice_note <- NULL; rv$pair_msg <- NULL
    choice_changed()
  })

  observeEvent(input$choice_quality, {
    req(rv$scan)
    S <- isolate(current_settings())
    withProgress(message = "Reading every trace once ...", value = 0, {
      rv$quality <- tp_choice_quality(E, rv$scan, S, TP$cache, function(i, n) setProgress(0.7 * i / n, detail = sprintf("%d of %d", i, n)))
      setProgress(0.7, message = "Checking that the forward and reverse read of each sample match ...")
      sample_checks(on_progress = function(i, n) setProgress(0.7 + 0.3 * i / n, detail = sprintf("%d of %d samples", i, n)))
    })
    rv$choice_v <- rv$choice_v + 1
  })

  # ---------------------------------------------------------------- Settings page
  slider_values <- reactive({
    ids <- names(TP_GUIDE)
    # whatever the page sends is forced into the range of its slider
    stats::setNames(lapply(ids, function(id) {
      g <- TP_GUIDE[[id]]
      tp_clamp(input[[paste0("s_", id)]], g$min, g$max, tp_slider_value(E$SETTINGS, id))
    }), ids)
  })
  current_settings <- reactive({
    S <- tp_apply_sliders(file_settings(), slider_values())
    S$blast_database <- tp_pick(input$s_database, c("16S", "core_nt", "nt"), S$blast_database)
    S$exclude_uncultured <- !isFALSE(input$s_exclude_uncultured)
    S$output_dir <- tp_path(input$output_dir)
    S$teach_mode <- FALSE
    E$tidy_settings(S)
  })
  recommended_settings <- function(S) {
    ids <- names(TP_GUIDE)
    E$tidy_settings(tp_apply_sliders(S, stats::setNames(lapply(ids, function(id) tp_slider_value(E$SETTINGS, id)), ids)))
  }
  unsafe_ids <- reactive({
    v <- slider_values()
    names(v)[!vapply(names(v), function(id) is.null(v[[id]]) || tp_is_safe(id, v[[id]]), TRUE)]
  })

  lapply(names(TP_GUIDE), function(id) {
    output[[paste0("hint_", id)]] <- renderUI({
      g <- TP_GUIDE[[id]]
      v <- input[[paste0("s_", id)]]
      tagList(
        div(class = "tp-hint", g$what,
            HTML(sprintf(" Recommended: <b>%s</b>. ", format(tp_slider_value(E$SETTINGS, id)))),
            span(class = "tp-safe", sprintf("Safe to play between %s and %s.", format(g$safe[1]), format(g$safe[2])))),
        if (!is.null(v) && !tp_is_safe(id, v))
          div(class = "tp-stopsign", span(class = "tp-stop-badge", "STOP"), tags$b(g$stop), " ", g$why))
    })
  })

  observeEvent(input$reset_defaults, {
    for (id in names(TP_GUIDE)) updateSliderInput(session, paste0("s_", id), value = tp_slider_value(E$SETTINGS, id))
    updateSelectInput(session, "s_database", selected = E$SETTINGS$blast_database)
    updateCheckboxInput(session, "s_exclude_uncultured", value = isTRUE(E$SETTINGS$exclude_uncultured))
    # where BLAST runs is a choice of place, not a number: it stays as it is
  })

  # ---------------------------------------------------------------- BLAST on this computer
  blast_where <- reactive(tp_pick(input$s_where, c("local", "ncbi"), "local"))
  blast_state <- reactiveVal(tp_blast_status())
  # the download (setup/get_blast.R) runs in a second R process; its lines are followed here
  blast_job_lines <- reactiveVal(character(0))
  blast_job_tick <- reactiveVal(0)
  observeEvent(input$blast_get, start_blast_job(character(0)))
  observeEvent(input$blast_update_db, start_blast_job("--db"))
  start_blast_job <- function(flags) {
    if (!is.null(TP$blast_job) && TP$blast_job$p$is_alive()) return()
    script <- file.path(dirname(TP$app_dir), "setup", "get_blast.R")
    log <- tempfile("taxapeak_getblast_", fileext = ".txt")
    env <- Sys.getenv(); env <- stats::setNames(as.character(env), names(env))
    env[["R_LIBS"]] <- paste(.libPaths(), collapse = .Platform$path.sep)
    p <- tryCatch(processx::process$new(tp_rscript(), c(script, flags), stdout = log, stderr = "2>&1", env = env,
                                        cleanup_tree = TRUE, windows_hide_window = TRUE), error = function(e) e)
    if (inherits(p, "error")) { blast_job_lines(paste("FAILED:", conditionMessage(p))); return() }
    TP$blast_job <- list(p = p, log = log)
    blast_job_lines("Starting ...")
    blast_job_tick(blast_job_tick() + 1)
  }
  observe({
    blast_job_tick()
    job <- TP$blast_job
    if (is.null(job)) return()
    alive <- job$p$is_alive()
    if (alive) invalidateLater(800, session)
    lines <- tp_read_console(job$log)
    isolate({
      if (!identical(lines, blast_job_lines()) && length(lines)) blast_job_lines(lines)
      if (!alive) {
        blast_state(tp_blast_status())
        if (!length(lines)) blast_job_lines("FAILED: the download stopped without a message.")
        TP$blast_job <- NULL
      }
    })
  })
  output$blast_local_box <- renderUI({
    st <- blast_state()
    lines <- blast_job_lines()
    busy <- !is.null(TP$blast_job)
    last <- utils::tail(lines[nzchar(lines)], 1)
    prog <- utils::tail(grep("^PROGRESS ", lines, value = TRUE), 1)
    failed <- length(last) && startsWith(last, "FAILED")
    status <- if (busy) {
      tp_banner(tags$b("Getting BLAST+ from NCBI ... "),
                if (length(prog)) sub("^PROGRESS ", "", prog) else utils::tail(grep("^PROGRESS ", lines, value = TRUE, invert = TRUE), 1),
                tone = "info")
    } else if (failed) tp_banner(sub("^FAILED: *", "It did not work: ", last), tone = "bad")
    else if (st$ready) div(class = "tp-hint", HTML("&#10003; "), tp_blast_status_text(st), if (!is.na(st$got)) paste0(" Downloaded on ", st$got, "."))
    else tp_banner(st$reason, " Get it once from NCBI (a download of a few hundred MB, checked against NCBI's checksums and kept in your own user profile: ", tags$code(st$home), ").",
                   if (blast_where() == "local") " Until then, choose \"At NCBI\" for a run with BLAST." else "", tone = "warn")
    tagList(status,
            div(class = "tp-row", style = "margin: 6px 0 12px;",
                if (!st$ready) actionButton("blast_get", "Get BLAST+ and the 16S database", class = "tp-btn tp-btn-small", disabled = if (busy) NA else NULL)
                else actionButton("blast_update_db", "Get a fresh copy of the 16S database", class = "tp-btn-ghost tp-btn-small", disabled = if (busy) NA else NULL)))
  })
  output$db_hint <- renderUI({
    if (blast_where() == "local" && !identical(input$s_database, "16S"))
      return(tp_banner("On this computer BLAST uses the 16S type-strain database. core_nt and nt are at NCBI only - choose \"At NCBI\" for them.", tone = "warn"))
    div(class = "tp-hint", "The database has the biggest effect of all. Use the 16S type strains for naming bacteria; use nt only when 16S finds nothing.")
  })
  output$type_only_box <- renderUI({
    db16 <- blast_where() == "local" || identical(input$s_database, "16S")
    if (db16) return(div(class = "tp-hint", HTML("&#10003; "), tags$b("Named only from type strains."),
                         " The 16S database holds the type strains of Bacteria and Archaea and nothing else."))
    tagList(checkboxInput("s_type_only", "Name only from type strains (search only sequences from type material)", FALSE, width = "100%"),
            div(class = "tp-hint", "Type strains are the reference strains that define each species. With this ticked, NCBI searches only sequences from type material (Entrez filter \"sequence from type\"), so a name can only come from a type strain. Fewer hits, but trustworthy ones."))
  })
  # what a run needs to know about BLAST
  blast_choice <- function() {
    where <- blast_where()
    list(where = where, local = if (where == "local") tp_blast_run_info() else NULL,
         type_only = where == "ncbi" && !identical(input$s_database, "16S") && isTRUE(input$s_type_only))
  }

  # read some samples once (kept for the whole session), then try numbers on them
  load_play <- function() {
    fu <- files_used()
    if (is.null(fu) || !any(fu$Status == "Used")) return(NULL)
    n <- suppressWarnings(as.numeric(input$play_n %||% 30))
    keys <- tp_play_keys(fu, if (is.na(n)) 30 else n)
    tp_play_load(E, fu, keys, TP$cache,
                 function(i, n) setProgress(0.8 * i / n, detail = sprintf("reading trace %d of %d", i, n)))
  }

  observeEvent(input$play_try, {
    S <- current_settings()
    res <- withProgress(message = "Trying your numbers ...", value = 0, {
      play <- load_play()
      if (is.null(play)) NULL else {
        setProgress(0.85, detail = "trimming and joining with your numbers")
        yours <- tp_play_once(E, play, S)
        setProgress(0.93, detail = "... and with the recommended numbers")
        rec <- tp_play_once(E, play, recommended_settings(S))
        list(yours = yours, rec = rec, reads = nrow(play$files))
      }
    })
    rv$play_res <- res %||% list(error = "Choose your files first (step 1), then come back.")
  })
  output$play_result <- renderUI({
    r <- rv$play_res
    if (is.null(r)) return(NULL)
    if (!is.null(r$error)) return(div(style = "margin-top: 12px;", tp_banner(r$error, tone = "warn")))
    v <- tp_play_verdict(r$yours, r$rec)
    out_of_range <- isolate(unsafe_ids())
    div(style = "margin-top: 14px;",
        tp_play_table(r$yours, r$rec),
        div(style = "margin-top: 12px;", tp_banner(v$text, tone = v$tone)),
        if (length(out_of_range))
          tp_banner(tags$b("Outside the safe range: "),
                    paste0(paste(vapply(out_of_range, function(id) TP_GUIDE[[id]]$label, ""), collapse = "; "), "."), tone = "bad"),
        div(class = "tp-help",
            tags$b("Hidden errors"), " = wrong bases you cannot see, estimated from the quality scores. 10 per 1,000 bases lowers the BLAST identity by 1 %. ",
            tags$b("Could reach species"), " = samples clean enough to reach the species threshold at all."))
  })

  observeEvent(input$sweep_go, {
    S <- current_settings()
    id <- input$sweep_setting
    g <- TP_GUIDE[[id]]
    res <- withProgress(message = paste0("Trying ", length(g$sweep), " values ..."), value = 0, {
      play <- load_play()
      if (is.null(play)) NULL else {
        setProgress(0.85, detail = "this takes a few seconds per value")
        tp_play_sweep(E, play, id, g$sweep, S)
      }
    })
    rv$sweep <- if (is.null(res)) list(error = "Choose your files first (step 1), then come back.") else
      list(id = id, res = res, current = input[[paste0("s_", id)]])
  })
  output$sweep_result <- renderUI({
    sw <- rv$sweep
    if (is.null(sw)) return(NULL)
    if (!is.null(sw$error)) return(div(style = "margin-top: 12px;", tp_banner(sw$error, tone = "warn")))
    div(style = "margin-top: 12px;",
        plotOutput("sweep_plot", height = "430px"),
        tp_banner(tp_sweep_verdict(sw$id, sw$res), tone = "info"))
  })
  output$sweep_plot <- renderPlot({
    sw <- rv$sweep
    req(sw, is.null(sw$error))
    suppressWarnings(print(tp_sweep_plot(sw$id, sw$res, sw$current)))
  }, res = 96)

  # ---------------------------------------------------------------- Traces on "Your numbers"
  # One sample at a time: the reads are read here (code/traces.R) and drawn by the page
  # (www/taxapeak.js); the cuts follow the trimming numbers as they are moved.
  trace_keys <- reactive(tp_trace_samples(files_used()))
  output$trace_controls <- renderUI({
    k <- trace_keys()
    if (!length(k)) return(div(class = "tp-banner info", "Choose your files in step 1 - then the traces of every sample can be looked at here."))
    sel <- isolate(input$trace_sample)
    if (is.null(sel) || !sel %in% k) sel <- k[[1]]
    div(class = "tp-row tp-trace-pick",
        actionButton("trace_prev", HTML("&#9664;"), class = "tp-btn-ghost tp-btn-small", title = "Previous sample", `aria-label` = "Previous sample"),
        div(class = "tp-grow", selectInput("trace_sample", "Sample", k, selected = sel, width = "100%")),
        actionButton("trace_next", HTML("&#9654;"), class = "tp-btn-ghost tp-btn-small", title = "Next sample", `aria-label` = "Next sample"),
        span(class = "tp-muted", sprintf("%d sample%s", length(k), if (length(k) == 1) "" else "s")))
  })
  trace_step <- function(by) {
    k <- trace_keys()
    if (!length(k)) return()
    i <- match(input$trace_sample, k)
    i <- if (is.na(i)) 1L else (i - 1L + by) %% length(k) + 1L
    updateSelectInput(session, "trace_sample", selected = k[[i]])
  }
  observeEvent(input$trace_prev, trace_step(-1L))
  observeEvent(input$trace_next, trace_step(1L))
  # the reads of the sample shown (NULL: nothing to show)
  trace_reads <- reactive({
    k <- trace_keys()
    key <- input$trace_sample
    if (!length(k) || is.null(key) || !key %in% k) return(NULL)
    list(key = key, label = names(k)[match(key, k)], reads = tp_trace_load(E, files_used(), key, TP$cache))
  })
  observe({
    rd <- trace_reads()
    session$sendCustomMessage("tp-traces", if (is.null(rd)) list(key = NULL, reads = list()) else
      tp_trace_payload(rd$key, rd$label, rd$reads))
  })
  trace_numbers <- debounce(reactive({
    S <- current_settings()
    list(yours = S, rec = recommended_settings(S))
  }), 200)
  observe({
    rd <- trace_reads()
    if (is.null(rd)) return()
    s <- trace_numbers()
    session$sendCustomMessage("tp-trace-cuts", tp_trace_cuts(E, rd$key, rd$reads, s$yours, s$rec))
  })
  output$trace_join <- renderUI({
    rd <- trace_reads()
    if (is.null(rd) || !length(rd$reads)) return(NULL)
    s <- trace_numbers()
    tp_trace_join_box(E, rd$reads, s$yours, s$rec)
  })

  # ---------------------------------------------------------------- Lessons and quizzes
  lessons <- reactive({
    l <- tp_lessons(E, current_settings())
    if (identical(blast_where(), "local")) tp_lessons_for_local_blast(l) else l
  })
  quiz_index <- reactive(which(vapply(lessons(), function(l) l$type == "quiz", TRUE)))

  quiz_ui <- function(k, q) {
    answered <- rv$quiz[[as.character(k)]]
    div(class = "tp-quiz",
        div(class = "tp-note-kicker", "Quick quiz"),
        h4(q$question),
        div(class = "tp-quiz-opts", lapply(seq_along(q$options), function(i) {
          cls <- if (is.null(answered)) "" else if (i == q$correct) "right" else if (i == answered) "wrong" else ""
          tags$button(type = "button", class = cls, `data-quiz` = k, `data-answer` = i,
                      disabled = if (is.null(answered)) NULL else NA,
                      sprintf("%s) %s", letters[i], q$options[i]))
        })),
        if (!is.null(answered))
          div(class = "tp-quiz-fb",
              if (answered == q$correct) span(class = "tp-ok", "Correct. ") else
                span(class = "tp-bad", sprintf("Not quite - the answer is %s). ", letters[q$correct])),
              q$explanation))
  }
  observeEvent(input$quiz_answer, {
    k <- as.character(input$quiz_answer$quiz)
    if (is.null(rv$quiz[[k]])) rv$quiz[[k]] <- as.integer(input$quiz_answer$answer)
  })

  output$learn_score <- renderUI({
    L <- lessons(); qi <- quiz_index()
    done <- intersect(as.character(qi), names(rv$quiz))
    if (!length(done)) return(NULL)
    right <- sum(vapply(done, function(k) rv$quiz[[k]] == L[[as.integer(k)]]$correct, TRUE))
    tp_banner(sprintf("Quiz score: %d of %d answered correctly (%d quizzes in total).", right, length(done), length(qi)),
              tone = if (right == length(done)) "ok" else "info")
  })
  output$learn_body <- renderUI({
    L <- lessons()
    steps <- unique(vapply(L, function(l) l$step, 0))
    tagList(lapply(steps, function(s) {
      items <- which(vapply(L, function(l) l$step == s, TRUE))
      title <- if (s == 0) "Before you start" else sprintf("Step %s - %s", s, L[[items[1]]]$step_title)
      tp_card(title = title, lapply(items, function(k) {
        l <- L[[k]]
        if (l$type == "quiz") quiz_ui(k, l) else
          tags$details(class = "tp-lesson", tags$summary(l$title), div(tp_lesson_body(l$paras)))
      }))
    }))
  })

  # ---------------------------------------------------------------- Run page
  run_alive <- function() !is.null(TP$run) && TP$run$p$is_alive()

  output$run_plan <- renderUI({
    mode <- input$run_mode %||% "qc"
    fu <- files_used()
    if (is.null(fu) || !any(fu$Status == "Used"))
      return(tp_banner("No files chosen yet. Go to step 1 first.", tone = "warn"))
    s <- tp_scan_summary(fu)
    n <- if (mode == "test") min(s$samples, max(1, round(input$test_n %||% 5))) else s$samples
    out <- tp_path(input$output_dir)
    lines <- list(tags$li(sprintf("%d sample%s will be trimmed and joined.", n, if (n == 1) "" else "s")))
    notes <- list()
    r <- choice_res()
    if (!is.null(r)) {
      what <- if (tp_has_readings(rv$scan) && tp_choice_is_default(rv$choice, rv$own)) "TaxaPeak's reading of your file names is used" else
        if (tp_has_readings(rv$scan)) "TaxaPeak's reading of your file names and your own choice of forward and reverse reads are used" else
          "Your own choice of forward and reverse reads is used"
      lines <- c(lines, list(tags$li(what, " (step 1). A list of which read went into which sample is saved as ",
                                     tags$code("TaxaPeak_read_choice.csv"), " in the results folder.")))
      if (length(r$problems)) notes <- c(notes, list(tp_banner("Your choice of reads has a problem - see step 1.", tone = "bad")))
    }
    if (mode != "qc") {
      bc <- blast_choice()
      if (bc$where == "local") {
        lines <- c(lines, list(
          tags$li("BLAST runs on this computer with BLAST+ against NCBI's 16S type-strain database: seconds, no queue. Only the names of the hits are looked up at NCBI (quick, needs the internet).")))
        if (is.null(bc$local))
          notes <- c(notes, list(tp_banner("BLAST+ is not on this computer yet: click \"Get BLAST+ and the 16S database\" in step 2, or choose \"At NCBI\" there.", tone = "bad")))
      } else {
        est <- tp_blast_estimate(n, E$SETTINGS$blast_batch_size)
        lines <- c(lines, list(
          tags$li(paste("The sequences that pass the quality check are sent to NCBI BLAST:", est$text)),
          if (bc$type_only) tags$li("Only sequences from type material are searched (step 2)."),
          tags$li("NCBI asks programs to wait between searches, and every search waits in NCBI's public queue. Finished searches are saved: if you stop, the next run continues where it stopped. For speed, choose \"On this computer\" in step 2.")))
        if (est$requests > 50)
          notes <- c(notes, list(tp_banner("This is a big job (more than 50 searches). NCBI asks that such jobs run at weekends or between 9 pm and 5 am US Eastern time.", tone = "warn")))
      }
      if (!tp_valid_email(ncbi()$email))
        notes <- c(notes, list(tp_banner("NCBI asks for your e-mail address when a program uses BLAST. Please add it on the Start page first.", tone = "warn")))
    } else {
      lines <- c(lines, list(tags$li("No internet is needed. You get the sequences (FASTA), the quality report and the chromatogram review.")))
    }
    lines <- c(lines, list(tags$li("Results go to: ", tags$code(if (nzchar(out)) out else "(no results folder chosen yet - see step 1)"))))
    unsafe <- unsafe_ids()
    if (length(unsafe))
      notes <- c(notes, list(tp_banner(tags$b("Some of your numbers are outside the safe range: "),
                                       paste0(paste(vapply(unsafe, function(id) TP_GUIDE[[id]]$label, ""), collapse = "; "),
                                              ". The run will work, but read the stop signs in step 2 first."), tone = "bad")))
    tagList(tags$ul(lines), notes)
  })

  observeEvent(input$run_start, {
    if (run_alive()) return()
    problems <- character(0)
    if (is.null(rv$scan) || !any(files_used()$Status == "Used")) problems <- c(problems, "Choose your .ab1 files first (step 1).")
    r <- choice_res()
    if (!is.null(r) && length(r$problems)) problems <- c(problems, paste("Your choice of reads (step 1):", paste(r$problems, collapse = " ")))
    out <- tp_path(input$output_dir)
    if (!nzchar(out)) problems <- c(problems, "Choose a folder for the results (step 1).")
    mode0 <- tp_pick(input$run_mode, c("qc", "test", "full"), "qc")
    bc <- blast_choice()
    if (mode0 != "qc" && bc$where == "local" && is.null(bc$local))
      problems <- c(problems, "BLAST on this computer is chosen (step 2), but BLAST+ is not set up yet: click \"Get BLAST+ and the 16S database\" in step 2, or choose \"At NCBI\".")
    if (length(problems)) {
      rv$run_msg <- list(tone = "bad", text = paste(problems, collapse = " "))
      return()
    }
    S <- current_settings()
    mode <- tp_pick(input$run_mode, c("qc", "test", "full"), "qc")
    S$run_blast <- mode != "qc"
    S$max_samples <- if (mode == "test") round(tp_clamp(input$test_n, 1, 500, 5)) else Inf
    choice <- if (is.null(r)) NULL else list(assign = r$assign, record = tp_choice_record(rv$scan, r, rv$own))
    run <- tryCatch(tp_run_start(TP$app_dir, S, ncbi(), choice, blast_local = if (S$run_blast) bc$local,
                                 type_only = S$run_blast && bc$type_only), error = function(e) e)
    if (inherits(run, "error")) {
      rv$run_msg <- list(tone = "bad", text = paste("The run could not start:", conditionMessage(run)))
      return()
    }
    rv$run_msg <- NULL
    rv$run_final <- ""
    rv$prog <- NULL
    rv$view <- list(key = NULL, pr = list(status = "running", step = 0L, detail = "Starting R and checking the packages ...",
                                          frac = 0.01, error = ""))
    TP$run <- run
    remember(input_dir = S$input_dir, output_dir = S$output_dir)
  })

  observeEvent(input$run_stop, {
    if (!run_alive()) return()
    TP$run$stopped <- TRUE
    tp_run_stop(TP$run)
  })

  # follow the run once a second
  observe({
    invalidateLater(1000, session)
    run <- TP$run
    if (is.null(run)) return()
    isolate({
      if (identical(rv$run_final, run$id)) return()
      pr <- tryCatch(tp_run_poll(run), error = function(e) NULL)
      if (is.null(pr)) return()
      old_n <- length(rv$prog$lines)
      rv$prog <- pr
      key <- list(pr$status, pr$step, pr$detail, round(pr$frac, 2), pr$error)
      if (!identical(key, rv$view$key)) rv$view <- list(key = key, pr = pr)
      if (length(pr$lines) != old_n) session$sendCustomMessage("tp-log", list())
      if (pr$status != "running") {
        rv$run_final <- run$id
        if (pr$status == "done") {
          tp_run_keep_result(run)
          res <- tryCatch(tp_load_results(E, run$settings$output_dir, rds = run$result), error = function(e) NULL)
          if (!is.null(res)) {
            rv$res <- res
            updateTextInput(session, "old_results_dir", value = run$settings$output_dir)
            showNotification("The run has finished. Here are your results.", type = "message", duration = 6)
            go("results")
          }
        }
      }
    })
  })

  output$run_buttons <- renderUI({
    pr <- rv$view$pr
    if (!is.null(pr) && pr$status == "running") actionButton("run_stop", "Stop", class = "tp-btn stop")
    else actionButton("run_start", if (is.null(pr)) "Start" else "Start again", class = "tp-btn big")
  })
  output$run_buttons_note <- renderUI({
    if (!is.null(rv$run_msg)) return(span(class = "tp-bad", rv$run_msg$text))
    pr <- rv$view$pr
    if (!is.null(pr) && pr$status == "running") span(class = "tp-muted", "Running. You may close this tab; the run goes on while the TaxaPeak window stays open.")
  })

  output$run_progress <- renderUI({
    pr <- rv$view$pr
    if (is.null(pr)) return(NULL)
    blast <- isTRUE(TP$run$blast)
    title <- switch(pr$status, running = "Working ...", done = "Finished", stopped = "Stopped", failed = "The run stopped with an error")
    names <- tp_step_names(isTRUE(TP$run$local))
    steps <- seq_along(names)
    shown <- if (blast) steps else setdiff(steps, c(6, 7))
    li <- lapply(shown, function(s) {
      state <- if (pr$step > s || pr$status == "done") "done" else if (pr$step == s && pr$status == "running") "now" else ""
      tags$li(class = state, span(class = "tp-dot", if (state == "done") HTML("&#10003;") else s), span(names[s]))
    })
    tp_card(title = title,
            div(class = "tp-run-detail",
                if (pr$status == "running") pr$detail
                else if (pr$status == "done") "All steps are done."
                else if (pr$status == "stopped") "You stopped the run. Finished BLAST searches are saved; start again to continue."
                else "Something went wrong. The message is below."),
            div(class = paste("tp-progress", if (pr$status %in% c("done")) "done" else if (pr$status != "running") "failed" else ""),
                div(style = sprintf("width: %.1f%%;", 100 * pr$frac))),
            div(class = "tp-muted", textOutput("run_elapsed", inline = TRUE)),
            if (pr$status == "running") tp_rtoe_warning(rv$prog$lines),
            tags$ol(class = "tp-steps", li),
            if (pr$status == "failed") div(style = "margin-top: 14px;",
              tp_banner(tags$b("What the pipeline said: "), tags$pre(class = "tp-code", style = "margin-top: 8px;", pr$error), tone = "bad"),
              tp_banner("Common reasons: the internet dropped during BLAST (start again - finished searches are saved); the results folder is on a drive that is no longer there; a results file is open in Excel.", tone = "info")))
  })
  output$run_elapsed <- renderText({
    pr <- rv$prog
    if (is.null(pr)) return("")
    sprintf("%s: %s", if (pr$status == "running") "Time so far" else "Time taken", tp_fmt_time(pr$elapsed))
  })
  output$run_has_log <- reactive(!is.null(rv$prog))
  outputOptions(output, "run_has_log", suspendWhenHidden = FALSE)
  output$run_log <- renderText({
    pr <- rv$prog
    if (is.null(pr)) return("")
    paste(utils::tail(pr$lines, 400), collapse = "\n")
  })
  outputOptions(output, "run_log", suspendWhenHidden = FALSE)

  output$run_lesson <- renderUI({
    pr <- rv$view$pr
    L <- lessons()
    step <- if (is.null(pr)) 0 else if (pr$status == "running") pr$step else if (pr$status == "done") 9 else -1
    if (step < 0) return(NULL)
    items <- which(vapply(L, function(l) l$step == step, TRUE))
    if (!length(items)) return(NULL)
    kicker <- if (is.null(pr)) "Before you start" else if (pr$status == "running") "While you wait" else "Now that it is done"
    tagList(lapply(items, function(k) {
      l <- L[[k]]
      if (l$type == "quiz") quiz_ui(k, l) else tp_lesson_note(l, kicker)
    }))
  })

  # ---------------------------------------------------------------- Results page
  observeEvent(input$load_old, {
    dir <- tp_path(input$old_results_dir)
    if (!nzchar(dir) || !dir.exists(dir)) {
      rv$old_msg <- list(tone = "bad", text = "This folder does not exist.")
      return()
    }
    res <- tryCatch(tp_load_results(E, dir), error = function(e) NULL)
    if (is.null(res)) {
      rv$old_msg <- list(tone = "bad", text = "No results were found in this folder. Choose the results folder of a finished run (it contains pipeline_settings.json).")
      return()
    }
    rv$res <- res
    rv$old_msg <- list(tone = "ok", text = sprintf("Opened the results in %s.", dir))
  })
  output$old_results_message <- renderUI({
    if (is.null(rv$old_msg)) return(NULL)
    div(style = "margin-top: 12px;", tp_banner(rv$old_msg$text, tone = rv$old_msg$tone))
  })

  # only files inside the results folder may be opened from the page
  observeEvent(input$open_path, {
    res <- rv$res
    path <- input$open_path
    root <- if (is.null(res)) "" else res$output_dir
    # documents inside the results folder only - never a program or a script (security.R)
    if (!tp_can_open(path, root) || !tp_open(path))
      showNotification("TaxaPeak opens only the documents of this run. Open the results folder to find other files.", type = "warning", duration = 10)
  })

  output$results_top <- renderUI({
    res <- rv$res
    if (is.null(res)) {
      return(tp_card(div(class = "tp-empty", tags$img(src = "logo-small.svg", alt = ""),
                         h3("No results yet"),
                         p("Run TaxaPeak (step 3), or open the results of an earlier run below."),
                         tp_goto("run", "Go to Run", "tp-btn"))))
    }
    c0 <- tp_summary_counts(res)
    S <- res$settings
    files <- tp_output_files(res$output_dir, S$output_prefix)
    xlsx <- if (!is.null(files)) files$Path[grepl("_Results.*\\.xlsx$", files$File)] else character(0)
    tagList(
      div(class = "tp-tiles",
          tp_tile(c0$samples, "samples"),
          tp_tile(c0$passed, "passed the quality check", if (c0$passed > 0) "good" else "bad"),
          if (c0$blast) tagList(
            tp_tile(c0$species, "named to species", "good"),
            tp_tile(c0$genus, "named to genus", "info"),
            tp_tile(c0$higher, "family or above", "warn"),
            tp_tile(c0$none, "not identified", if (c0$none > 0) "bad" else ""))),
      if (!c0$blast) tp_banner("BLAST was not part of this run, so there are no names yet. You have the sequences and the quality figures. For names, run again with BLAST (step 3).", tone = "info"),
      if (c0$blast && isTRUE(c0$blast_problems > 0))
        tp_banner(sprintf("%d sample(s) had a BLAST problem. Run again: finished searches are saved, only these are repeated.", c0$blast_problems), tone = "warn"),
      tp_short_hint(res),
      tp_card(div(class = "tp-row", style = "align-items: center;",
                  div(class = "tp-grow", tags$b("Everything is saved in: "), tags$code(res$output_dir)),
                  if (length(xlsx)) tp_open_btn(xlsx[1], "Open the Excel report", "tp-btn"),
                  tp_open_btn(res$output_dir, "Open the folder"))))
  })

  output$results_body <- renderUI({
    res <- rv$res
    if (is.null(res)) return(NULL)
    has_id <- !is.null(res$identification) && nrow(res$identification) > 0
    groups <- if (has_id) unique(res$identification$Group) else character(0)
    tabs <- list(
      if (has_id) tabPanel("Names", value = "names",
        tp_card(title = "The name of each sample", sub = "Click a row to see the BLAST hits and the traces of that sample.",
                DT::DTOutput("res_names"))),
      if (has_id) tabPanel("Charts", value = "charts",
        tp_card(div(class = "tp-row",
                    selectInput("res_rank", "Rank", E$RANKS, selected = "Genus", width = "200px"),
                    if (length(groups) > 1) checkboxInput("res_bygroup", "One pie per group", TRUE)),
                plotOutput("res_pie", height = "500px"),
                if (length(groups) > 1) plotOutput("res_bar", height = "440px"),
                div(class = "tp-help", "Only the carefully assigned names are plotted. A sample named to genus appears as '(not identified to species)' in the species chart. That is honest reporting, not a failure."))),
      tabPanel("One sample", value = "sample",
        tp_card(selectInput("res_sample", "Sample", tp_sample_choices(res), width = "100%"),
                uiOutput("sample_card")),
        uiOutput("sample_traces")),
      tabPanel("Quality", value = "quality",
        tp_card(title = "How each sequence was built", sub = "Errors = hidden errors per 1,000 bases, estimated from the quality scores. Ambiguous = % of N / IUPAC letters.",
                DT::DTOutput("res_qc"))),
      tabPanel("Check these", value = "review", uiOutput("res_review")),
      tabPanel("Files", value = "files", uiOutput("res_files")))
    tabs <- tabs[!vapply(tabs, is.null, TRUE)]
    div(class = "tp-tabs", do.call(tabsetPanel, c(list(id = "res_tab", type = "pills"), tabs)))
  })

  dt_opts <- function(n = 10) list(pageLength = n, lengthChange = FALSE, scrollX = TRUE, order = list(),
                                   columnDefs = list(list(visible = FALSE, targets = 0)))
  output$res_names <- DT::renderDT({
    res <- rv$res
    req(res, !is.null(res$identification))
    d <- tp_names_table(res)
    names(d) <- c("Key", "Group", "Sample", "Name", "Rank", "Confidence", "Identity %", "Cover %", "Length", "Note")
    DT::datatable(d, rownames = FALSE, escape = FALSE, selection = "single", class = "hover", options = dt_opts(10))
  })
  output$res_qc <- DT::renderDT({
    res <- rv$res
    req(res)
    d <- tp_qc_table(res)
    names(d) <- c("Key", "Group", "Sample", "Reads", "Result", "Built from", "Length", "Overlap", "Corrected", "Ambiguous %", "Errors", "Why")
    DT::datatable(d, rownames = FALSE, escape = FALSE, selection = "single", class = "hover", options = dt_opts(10))
  })
  pick_sample <- function(key) {
    if (is.null(key) || is.na(key)) return()
    updateSelectInput(session, "res_sample", selected = key)
    updateTabsetPanel(session, "res_tab", selected = "sample")
  }
  observeEvent(input$res_names_rows_selected, pick_sample(rv$res$identification$Sample_Key[input$res_names_rows_selected]))
  observeEvent(input$res_qc_rows_selected, pick_sample(rv$res$pairs$Sample_Key[input$res_qc_rows_selected]))
  observeEvent(input$pick_sample, pick_sample(input$pick_sample))

  output$res_pie <- renderPlot({
    res <- rv$res
    req(res, !is.null(res$identification), input$res_rank)
    by_group <- isTRUE(input$res_bygroup) && length(unique(res$identification$Group)) > 1
    cnt <- E$chart_counts(res$identification, input$res_rank, res$settings, by_group = by_group)
    validate(need(!is.null(cnt), "Nothing to plot at this rank."))
    print(E$pie_chart(cnt, input$res_rank, if (by_group) "(by group)" else ""))
  }, res = 96)
  output$res_bar <- renderPlot({
    res <- rv$res
    req(res, !is.null(res$identification), input$res_rank)
    cnt <- E$chart_counts(res$identification, input$res_rank, res$settings, by_group = TRUE)
    validate(need(!is.null(cnt), "Nothing to plot at this rank."))
    print(E$bar_chart(cnt, input$res_rank))
  }, res = 96)

  output$sample_card <- renderUI({
    res <- rv$res
    key <- input$res_sample
    req(res, key)
    p <- res$pairs[res$pairs$Sample_Key == key, , drop = FALSE]
    req(nrow(p) == 1)
    id <- if (!is.null(res$identification)) res$identification[res$identification$Sample_Key == key, , drop = FALSE] else NULL
    hits <- if (!is.null(res$hits)) res$hits[res$hits$Sample_Key == key, , drop = FALSE] else NULL
    fact <- function(label, value) tags$tr(tags$th(style = "width: 210px; text-transform: none; font-size: 14px; letter-spacing: 0;", label), tags$td(value))
    name_row <- if (!is.null(id) && nrow(id)) {
      nm <- if (is.na(id$Assigned_Name)) "Not identified" else id$Assigned_Name
      tagList(
        fact("Name", tagList(if (id$Assigned_Rank %in% c("Species", "Genus")) tags$i(nm) else nm, " ",
                             tp_pill(paste0(id$Assigned_Rank, " - confidence ", id$Confidence), id$Confidence))),
        fact("Best identity / query cover", sprintf("%s %% / %s %%", tp_num(id$Best_Identity, 2), tp_num(id$Query_Cover, 0))),
        if (!is.na(id$Competing_Species) && nzchar(id$Competing_Species)) fact("Species that match equally well", tags$i(id$Competing_Species)),
        if (!is.na(id$Note) && nzchar(id$Note)) fact("Note", id$Note))
    }
    hit_table <- if (!is.null(hits) && nrow(hits)) {
      h <- utils::head(hits, 10)
      sci <- if ("Scientific_Name" %in% names(h)) ifelse(is.na(h$Scientific_Name), h$Description, h$Scientific_Name) else h$Description
      div(class = "tp-scroll", style = "margin-top: 14px;",
          tags$b("Best BLAST hits"),
          tags$table(class = "tp-table",
                     tags$thead(tags$tr(tags$th("Organism"), tags$th("Accession"), tags$th(class = "num", "Identity %"),
                                        tags$th(class = "num", "Cover %"), tags$th(class = "num", "E-value"))),
                     tags$tbody(lapply(seq_len(nrow(h)), function(i)
                       tags$tr(tags$td(tags$i(sci[i])), tags$td(h$Accession[i]),
                               tags$td(class = "num", tp_num(h$Pct_Identity[i], 2)),
                               tags$td(class = "num", tp_num(h$Query_Cover[i] %||% NA, 0)),
                               tags$td(class = "num", format(h$E_Value[i], digits = 2)))))))
    }
    tagList(
      tags$table(class = "tp-table",
        tags$tbody(
          fact("Sample", tagList(tags$b(p$Name %||% p$Sample_ID), span(class = "tp-muted", paste0("  (", p$Sample_Key, "; ", p$Sample_Label, ")")))),
          name_row,
          fact("Quality check", tagList(tp_pill(if (p$Pass) "Passed" else "Failed", if (p$Pass) "ok" else "bad"), " ",
                                        if (nzchar(p$Fail_Reason)) p$Fail_Reason else if (nzchar(p$Note)) p$Note)),
          fact("Reads", sprintf("%s  (forward %s bp, reverse %s bp after trimming)", p$Reads,
                                ifelse(is.na(p$F_Trimmed), "-", p$F_Trimmed), ifelse(is.na(p$R_Trimmed), "-", p$R_Trimmed))),
          fact("Final sequence", sprintf("%s, %d bp, %s %% ambiguous, %s disagreements corrected, %s hidden errors per 1,000",
                                         p$Method, p$Length, tp_num(p$Pct_Ambiguous, 1), p$Bases_Corrected, tp_num(p$Errors_per_kb, 1))))),
      if (nzchar(p$Sequence)) div(style = "margin-top: 12px;", tags$b("Sequence"), div(class = "tp-seq", p$Sequence)),
      hit_table)
  })

  output$sample_traces <- renderUI({
    res <- rv$res
    key <- input$res_sample
    req(res, key)
    tr <- tp_sample_traces(res, key)
    if (is.null(tr)) return(NULL)
    present <- file.exists(tr$Path)
    tp_card(title = "Chromatograms",
            sub = "Hatched = removed by quality trimming. Good peaks are sharp, evenly spaced and one colour per position. Two colours under one base at many positions = two templates in the tube.",
            if (!all(present)) tp_banner("The .ab1 files of this sample are no longer where they were during the run: ",
                                         tags$code(dirname(tr$Path[1])), tone = "warn"),
            lapply(which(present), function(i)
              plotOutput(paste0("trace_", if (tr$Read[i] == "forward") "f" else "r"), height = paste0(tp_trace_height(tr$Raw_Length[i]), "px"))))
  })
  draw_one <- function(read) {
    renderPlot({
      res <- rv$res
      key <- input$res_sample
      req(res, key)
      tr <- tp_sample_traces(res, key)
      req(!is.null(tr))
      t <- tr[tr$Read == read, , drop = FALSE]
      req(nrow(t) == 1, file.exists(t$Path))
      E$draw_trace(t$Path, sprintf("%s  -  %s read: %s", key, read, t$File), t$Trim_Start, t$Trim_End, t$Raw_Length)
    }, res = 96)
  }
  output$trace_f <- draw_one("forward")
  output$trace_r <- draw_one("reverse")

  output$res_review <- renderUI({
    res <- rv$res
    req(res)
    rev <- tp_review_table(E, res)
    if (is.null(rev))
      return(tp_card(tp_banner("No sample needs a second look: nothing failed, and no result is doubtful.", tone = "ok")))
    tp_card(title = sprintf("%d sample%s deserve a look", nrow(rev), if (nrow(rev) == 1) "" else "s"),
            sub = "Most important first. Look at the traces before you trust or discard a result.",
            div(class = "tp-scroll",
                tags$table(class = "tp-table",
                           tags$thead(tags$tr(tags$th("Why"), tags$th("Sample"), tags$th("Details"), tags$th(""))),
                           tags$tbody(lapply(seq_len(nrow(rev)), function(i) {
                             is_ctrl <- startsWith(rev$Sample_Key[i], "CTRL")
                             tags$tr(tags$td(tp_pill(rev$Kind[i], rev$Tone[i])),
                                     tags$td(if (is_ctrl) rev$Sample_Label[i] else paste(rev$Sample_Key[i], "-",
                                                                                          res$pairs$Name[match(rev$Sample_Key[i], res$pairs$Sample_Key)] %||% rev$Sample_ID[i])),
                                     tags$td(rev$Reason[i]),
                                     tags$td(if (!is_ctrl) tags$button(type = "button", class = "tp-btn-ghost", `data-pick` = rev$Sample_Key[i], "Traces")))
                           })))),
            div(class = "tp-help", "The traces of the first samples of this list are also drawn in the Chromatogram_Review PDF (see Files)."))
  })

  output$res_files <- renderUI({
    res <- rv$res
    req(res)
    files <- tp_output_files(res$output_dir, res$settings$output_prefix)
    if (is.null(files)) return(tp_card(tp_banner("The result files are no longer in this folder.", tone = "warn")))
    tp_card(title = "The files of this run",
            sub = "They are already on your computer. 'Open' starts the program your computer uses for that kind of file.",
            tags$ul(class = "tp-files", lapply(seq_len(nrow(files)), function(i)
              tags$li(div(class = "tp-file-main", div(class = "tp-file-name", files$File[i]), div(class = "tp-file-what", files$What[i])),
                      span(class = "tp-muted", sprintf("%s KB", format(files$Size_KB[i], big.mark = ","))),
                      tp_open_btn(files$Path[i], "Open")))))
  })

  # ---------------------------------------------------------------- Tree page
  tree_style <- reactiveVal(NULL)      # your names, groups and colours (code/tree.R)
  tree_style_v <- reactiveVal(0)       # +1 when the editor has to be drawn again
  tree_files <- reactiveVal(NULL)      # the files of the tree in the results folder
  tree_saved <- reactiveVal(NULL)      # the last picture you saved
  observeEvent(rv$res, { rv$tree <- NULL; tree_style(NULL); tree_files(NULL); tree_saved(NULL) }, ignoreNULL = FALSE)

  tree_ref_word <- function(res) if (identical(res$settings$blast_database, "16S") || isTRUE(res$settings$type_strains_only)) "type strains" else "reference sequences"

  output$tree_setup <- renderUI({
    res <- rv$res
    if (is.null(res))
      return(tp_card(div(class = "tp-empty", tags$img(src = "logo-small.svg", alt = ""), h3("No results yet"),
                         p("A tree is built from the sequences of a finished run. Run TaxaPeak first (step 3), or open earlier results (step 4)."),
                         tp_goto("run", "Go to Run", "tp-btn"))))
    miss <- tp_tree_missing()
    if (length(miss))
      return(tp_card(tp_banner(tags$b("The tree packages are not installed yet: "),
                               paste0(paste(miss, collapse = ", "), ". Close TaxaPeak and double-click Setup_TaxaPeak.bat again (it needs the internet once)."), tone = "warn")))
    smp <- tp_tree_samples(res)
    if (nrow(smp) < 1)
      return(tp_card(tp_banner("No sample of this run passed the quality check, so there is nothing to put into a tree.", tone = "warn")))
    groups <- sort(unique(smp$Group)); genera <- sort(unique(smp$Genus))
    has_hits <- !is.null(res$hits) && nrow(res$hits) > 0
    word <- tree_ref_word(res)
    tp_card(title = "What goes into the tree?",
      div(class = "tp-grid2",
        div(
          if (length(groups) > 1) selectInput("tree_groups", "Groups", groups, selected = groups, multiple = TRUE, width = "100%"),
          if (length(genera) > 1) selectInput("tree_genera", "Only these genera (leave empty for all)", genera, multiple = TRUE, width = "100%"),
          radioButtons("tree_refs", paste0("Add ", word, " from NCBI"), width = "100%",
                       choices = if (has_hits) stats::setNames(c("0", "1", "3"),
                                                               c("None - only my samples", "The best match of each sample (recommended)", "The 3 best matches of each sample"))
                                 else c("None - this run has no BLAST hits, so only your samples can be used" = "0"),
                       selected = if (has_hits) "1" else "0"),
          if (has_hits) textInput("tree_extra", "Extra accession numbers (optional, for example an outgroup)", width = "100%",
                                  placeholder = "NR_024570.1, NR_...")),
        div(
          selectInput("tree_method", "How to build the tree", TP_TREE_METHODS, width = "100%"),
          conditionalPanel("input.tree_method != 'ml'",
            selectInput("tree_model", "How to count the differences", TP_TREE_MODELS, width = "100%"),
            selectInput("tree_boot", "Bootstrap (how sure is each branch?)",
                        c("None (fastest)" = "0", "100 repeats" = "100", "500 repeats (slower)" = "500"), selected = "100", width = "100%")),
          sliderInput("tree_min_shared", "Two sequences must share at least this many bases", min = 100, max = 1000, value = 300, step = 50, width = "100%"),
          uiOutput("tree_shared_hint"))),
      uiOutput("tree_count"),
      div(class = "tp-actions", actionButton("tree_build", "Build the tree", class = "tp-btn big")))
  })

  output$tree_shared_hint <- renderUI({
    v <- tp_clamp(input$tree_min_shared, 100, 1000, 300)
    tagList(
      div(class = "tp-hint", "A forward-only read and a reverse-only read cover different ends of the gene. Sequences that share fewer bases than this with others are left out. ",
          span(class = "tp-safe", "300 or more is a sensible choice (a rule of thumb, not a published limit).")),
      if (v < 300) div(class = "tp-stopsign", span(class = "tp-stop-badge", "STOP"), tags$b("Below 300 shared bases a distance is noisy."),
                       " A few chance differences then decide where a sequence sits in the tree."))
  })

  tree_choice <- reactive({
    res <- rv$res
    if (is.null(res)) return(NULL)
    smp <- tp_tree_samples(res, input$tree_groups, input$tree_genera)
    n_ref <- as.integer(tp_pick(input$tree_refs, c("0", "1", "3"), "0"))
    acc <- unique(c(if (!is.na(n_ref) && n_ref > 0) tp_tree_ref_accessions(res, smp$Key, n_ref)$Accession,
                    tp_parse_accessions(input$tree_extra)))
    list(samples = smp, accessions = acc)
  })
  output$tree_count <- renderUI({
    ch <- tree_choice()
    if (is.null(ch)) return(NULL)
    n <- nrow(ch$samples); m <- length(ch$accessions)
    tone <- if (n + m < 3 || n + m > TP_TREE_MAX) "warn" else "info"
    tp_banner(paste0(
      sprintf("%d sample%s chosen", n, if (n == 1) "" else "s"),
      if (m) sprintf(" + %d %s from NCBI (the internet is needed the first time; they are kept in your results folder)", m, tree_ref_word(rv$res)),
      ". ",
      if (n + m < 3) "A tree needs at least 3 sequences."
      else if (n + m > TP_TREE_MAX) sprintf("That is too many for one tree (limit %d). Choose one group or a few genera.", TP_TREE_MAX)
      else if (n + m > 150) "A tree this big takes a few minutes: lining up about half a minute, maximum likelihood or 500 bootstrap repeats a few minutes more. The tree is tall; save it as a picture to see it whole."
      else if (n + m > 60) "A tree this big takes a minute or two to line up."
      else ""), tone = tone)
  })

  observeEvent(input$tree_build, {
    res <- rv$res
    ch <- tree_choice()
    if (is.null(res) || is.null(ch)) return()
    out <- withProgress(message = "Building the tree", value = 0.05, {
      tryCatch({
        if (!nrow(ch$samples)) stop("No sample is chosen.", call. = FALSE)
        refs <- NULL; missing <- character(0)
        if (length(ch$accessions)) {
          setProgress(0.1, detail = sprintf("getting %d sequence(s) from NCBI ...", length(ch$accessions)))
          S <- res$settings
          S$ncbi_email <- ncbi()$email; S$ncbi_api_key <- ncbi()$key
          fe <- tp_fetch_fasta(E, ch$accessions, S, file.path(res$output_dir, "cache"))
          missing <- attr(fe, "missing")
          refs <- tp_tree_refs(fe)
        }
        rows <- rbind(ch$samples, refs)
        step <- 0.3
        obj <- tp_tree_run(rows, tp_pick(input$tree_method, unname(TP_TREE_METHODS), "nj"), tp_pick(input$tree_model, unname(TP_TREE_MODELS), "K80"),
                           as.integer(tp_pick(input$tree_boot, c("0", "100", "500"), "0")), tp_clamp(input$tree_min_shared, 100, 1000, 300), E$revcomp,
                           on_step = function(text) { step <<- min(0.85, step + 0.2); setProgress(step, detail = text) })
        setProgress(0.92, detail = "saving the tree files ...")
        obj$ref_word <- tree_ref_word(res)
        # your names, groups and colours of the last tree (or of an earlier visit) are kept
        obj$style <- tp_tree_style_fit(tree_style() %||% tp_tree_style_read(res$output_dir), obj$tips, obj$ref_word)
        obj$files <- tryCatch(tp_tree_write(obj, res$output_dir, res$settings$output_prefix, obj$style), error = function(e) NULL)
        obj$missing <- missing
        obj
      }, error = function(e) list(error = conditionMessage(e)))
    })
    rv$tree <- out
    tree_saved(NULL)
    if (is.null(out$error)) {
      tree_style(out$style)
      tree_files(out$files)
      tree_style_v(tree_style_v() + 1)
    }
  })

  output$tree_result <- renderUI({
    tr <- rv$tree
    if (is.null(tr)) return(NULL)
    if (!is.null(tr$error)) return(tp_card(tp_banner(tags$b("The tree could not be built. "), tr$error, tone = "bad")))
    n_s <- sum(tr$tips$Kind == "sample"); n_r <- sum(tr$tips$Kind == "ref")
    roots <- c("midpoint", "none", tr$tips$Label)
    names(roots) <- c("In the middle of the longest path (midpoint)", "Not rooted - as the method built it", paste("On:", tr$tips$Label))
    tagList(
      tp_card(title = sprintf("%s tree of %d sequences", sub("^(.)", "\\U\\1", tp_method_name(tr$method), perl = TRUE), nrow(tr$tips)),
        tp_banner(sprintf("%d sample%s%s, lined up over %s positions. Every pair shares at least %s bases. Model: %s.%s",
                          n_s, if (n_s == 1) "" else "s", if (n_r) sprintf(" and %d %s", n_r, tr$ref_word) else "",
                          format(tr$sites, big.mark = ","), format(tr$min_shared_seen, big.mark = ","), tr$model,
                          if (tr$boot > 0) sprintf(" Bootstrap: %d repeats.", tr$boot) else ""), tone = "ok"),
        if (length(tr$dropped))
          tp_banner(tags$b(sprintf("%d sequence(s) were left out", length(tr$dropped))),
                    paste0(sprintf(" because they share fewer than %d bases with others (they cover another part of the gene): ", tr$min_shared),
                           paste(tr$dropped, collapse = "; "), "."), tone = "warn"),
        if (length(tr$missing))
          tp_banner(tags$b("Not received from NCBI: "),
                    paste0(paste(tr$missing, collapse = ", "), ". Check the internet connection and the accession numbers, then build again."), tone = "warn"),
        if (isTRUE(tr$lowest$value < 75))
          tp_banner(tags$b("Are these all the same gene? "),
                    sprintf("The least similar pair (%s and %s) is only %.0f %% identical. Two bacteria that differ this much would not even share a phylum (below 75 %%, Yarza et al. 2014). Check that every sequence is a 16S sequence. A tree of unrelated sequences means nothing.",
                            tr$lowest$a, tr$lowest$b, tr$lowest$value), tone = "bad"),
        if (n_r == 0 && n_s > 0)
          tp_banner("Only your own samples are in this tree. It shows who is similar to whom, but not what they are similar to. Add type strains to see that.", tone = "info"),
        div(class = "tp-row",
            selectInput("tree_view", "Show as", TP_TREE_VIEWS, width = "340px"),
            selectInput("tree_root", "Root", roots, width = "380px"),
            if (tr$boot > 0) checkboxInput("tree_show_boot", "Show bootstrap numbers", TRUE)),
        tp_draw_panel(tp_draw_fit(isolate(tree_style())$draw), tr$boot > 0),
        if (tr$boot > 0) div(class = "tp-legend", span(tags$b(style = "color:#C42A37;", "87"), "= bootstrap %")),
        uiOutput("tree_plot_ui")),
      uiOutput("tree_style_card"),
      uiOutput("tree_export_card"),
      div(class = "tp-tabs", tabsetPanel(id = "tree_tab", type = "pills",
        tabPanel("How similar?", value = "identity",
                 tp_card(title = "Percent identity of every pair",
                         sub = "The numbers behind the tree. The order is the order of the tree, so similar sequences sit next to each other.",
                         plotOutput("tree_identity", height = paste0(tp_identity_height(nrow(tr$tips)), "px")))),
        tabPanel("Alignment", value = "alignment",
                 tp_card(title = "The sequences, lined up",
                         plotOutput("tree_alignment", height = paste0(tp_alignment_height(nrow(tr$tips)), "px")),
                         plotOutput("tree_conservation", height = "360px"))),
        tabPanel("Files", value = "files",
                 tp_card(title = "The files of this tree", sub = "Saved in your results folder. The Newick file opens in MEGA, FigTree or iTOL.",
                         uiOutput("tree_files_list"),
                         div(class = "tp-actions",
                             actionButton("tree_files_again", "Save the files again with your names and colours", class = "tp-btn-ghost")))))))
  })
  output$tree_files_list <- renderUI({
    f <- tree_files()
    if (is.null(f)) return(tp_banner("The files could not be written (is the PDF open in another program?).", tone = "warn"))
    what <- c(newick = "The tree (Newick text)", fasta = "The aligned sequences (FASTA)", identity = "Percent identity of every pair (CSV)",
              pdf = "Phylogram, cladogram and the charts (PDF)", methods = "A methods paragraph with references (text)",
              names = "The names, groups and colours of the tree (CSV)")
    tags$ul(class = "tp-files", lapply(seq_along(f), function(i)
      tags$li(div(class = "tp-file-main", div(class = "tp-file-name", basename(f[[i]])), div(class = "tp-file-what", what[[names(f)[i]]] %||% "")),
              tp_open_btn(f[[i]], "Open"))))
  })
  observeEvent(input$tree_files_again, {
    tr <- rv$tree; res <- rv$res
    if (is.null(tr) || !is.null(tr$error) || is.null(res)) return()
    f <- withProgress(message = "Saving the tree files ...", value = 0.5,
                      tryCatch(tp_tree_write(tr, res$output_dir, res$settings$output_prefix, tree_style()), error = function(e) NULL))
    tree_files(f)
    if (!is.null(f)) showNotification("The tree files were saved again with your names and colours.", type = "message", duration = 4)
  })

  # groups in the legend: only a change of their number changes the height of the picture
  tree_legend_n <- reactiveVal(0)
  observe({
    tr <- rv$tree; st <- tree_style()
    n <- if (is.null(tr) || !is.null(tr$error) || is.null(st)) 0 else NROW(tp_style_legend(st, tp_tree_style_for(st, tr$tips$Label)$key))
    tree_legend_n(n)
  })
  # the drawing panel: every change is checked (tp_draw_fit) and kept with the names and colours
  tree_space <- reactiveVal(1)
  observe({
    v <- list(arms = input$tree_draw_arms, slant = input$tree_draw_slant,
              stretch = if (!is.null(input$tree_draw_stretch)) suppressWarnings(as.numeric(input$tree_draw_stretch[1])) / 100,
              line = input$tree_draw_line, space = input$tree_draw_space, align = input$tree_draw_align, order = input$tree_draw_order,
              boot_min = input$tree_draw_boot, scale_bar = input$tree_draw_scale)
    v <- v[!vapply(v, is.null, TRUE)]
    if (!length(v)) return()
    st <- isolate(tree_style())
    if (is.null(st)) return()
    new <- tp_draw_fit(v, base = tp_draw_fit(st$draw))
    if (!identical(new, st$draw)) { st$draw <- new; tree_style(st) }
  })
  observe({
    sp <- tp_draw_fit(tree_style()$draw)$space
    if (!identical(sp, isolate(tree_space()))) tree_space(sp)
  })
  output$tree_plot_ui <- renderUI({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    plotOutput("tree_plot", height = paste0(tp_tree_height(nrow(tr$tips), tp_pick(input$tree_view, unname(TP_TREE_VIEWS), "phylogram"), tree_legend_n(),
                                                           tree_space()), "px"))
  })
  tree_rooted <- reactive({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    tp_root_tree(tr$tree, input$tree_root %||% "midpoint")
  })
  output$tree_plot <- renderPlot({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    tp_plot_tree(tree_rooted(), tr$tips, tp_pick(input$tree_view, unname(TP_TREE_VIEWS), "phylogram"), show_boot = !isFALSE(input$tree_show_boot),
                 style = tree_style())
  }, res = 96)
  output$tree_identity <- renderPlot({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    nm <- tp_style_named(tr, tree_style())
    print(tp_plot_identity(nm$identity, unname(nm$map[tp_tip_order(tree_rooted())])))
  }, res = 96)
  output$tree_alignment <- renderPlot({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    nm <- tp_style_named(tr, tree_style())
    print(tp_plot_alignment(nm$aln, unname(nm$map[tp_tip_order(tree_rooted())])))
  }, res = 96)

  # ---- your names, colours and groups
  output$tree_style_card <- renderUI({
    tree_style_v()
    tr <- rv$tree
    req(tr, is.null(tr$error))
    st <- isolate(tree_style())
    req(st)
    tp_card(title = "Names, colours and groups",
            sub = paste("Give the sequences the names you want in the picture, put them into groups of your own and give every group a colour.",
                        "The tree above, the pictures you save and the tree files use them. They are kept in the results folder for the next tree."),
            tp_tree_style_box(tr$tips, st, tp_tip_order(isolate(tree_rooted()))))
  })
  # what the editor sends: {what, row(s), key, value} - rows are numbers of the tree's sequences,
  # keys are keys of its groups; anything else is ignored
  observeEvent(input$tree_style, {
    ev <- input$tree_style
    tr <- rv$tree; st <- tree_style()
    if (is.null(tr) || !is.null(tr$error) || is.null(st) || !is.list(ev)) return()
    tips <- tr$tips; n <- nrow(tips)
    what <- tp_pick(ev$what, c("name", "group", "colour", "gname", "gadd", "gdel", "bulk", "opt", "pattern", "reset"), "")
    rows <- function(x) { r <- suppressWarnings(as.integer(unlist(x))); unique(r[!is.na(r) & r >= 1 & r <= n]) }
    key <- function(x) { k <- suppressWarnings(as.character(unlist(x)))[1]; if (length(k) && !is.na(k) && k %in% st$groups$Key) k else NA_character_ }
    redraw <- TRUE
    if (what == "name") {
      r <- rows(ev$row); v <- tp_style_text(ev$value)
      if (length(r) == 1) st$name[[tips$Label[r]]] <- if (nzchar(v)) v else tips$Label[r]
      redraw <- FALSE
    } else if (what == "group") {
      r <- rows(ev$row); k <- key(ev$key)
      if (length(r) == 1 && !is.na(k)) st$group[[tips$Label[r]]] <- k
    } else if (what == "colour") {
      k <- key(ev$key)
      if (!is.na(k) && k != "none") st$groups$Colour[st$groups$Key == k] <- tp_style_colour(ev$value, st$groups$Colour[st$groups$Key == k])
      redraw <- FALSE
    } else if (what == "gname") {
      k <- key(ev$key); v <- tp_style_text(ev$value, 40)
      if (!is.na(k) && k != "none" && nzchar(v)) st$groups$Name[st$groups$Key == k] <- v
    } else if (what == "gadd") {
      v <- tp_style_text(ev$value, 40)
      own <- grep("^u[0-9]+$", st$groups$Key, value = TRUE)
      if (nzchar(v) && length(own) < TP_STYLE_MAX_GROUPS) {
        k <- paste0("u", max(c(0, suppressWarnings(as.integer(sub("^u", "", own))))) + 1)
        colour <- setdiff(c(TP_GROUP_COLORS, "#E63946", "#2F6FE0", "#F2A31B", "#139E8B"), st$groups$Colour)[1] %|na|% "#7F3C8D"
        none <- st$groups$Key == "none"
        st$groups <- rbind(st$groups[!none, , drop = FALSE], data.frame(Key = k, Name = v, Colour = colour, stringsAsFactors = FALSE),
                           st$groups[none, , drop = FALSE])
      }
    } else if (what == "gdel") {
      k <- key(ev$key)
      if (!is.na(k) && grepl("^u[0-9]+$", k)) {
        st$group[st$group == k] <- "none"
        st$groups <- st$groups[st$groups$Key != k, , drop = FALSE]
      }
    } else if (what == "bulk") {
      r <- rows(ev$rows); k <- key(ev$key)
      if (length(r) && !is.na(k)) st$group[tips$Label[r]] <- k
    } else if (what == "opt") {
      k <- tp_pick(ev$key, names(TP_STYLE_OPTS), "")
      if (nzchar(k)) st$opts[[k]] <- isTRUE(as.logical(ev$value))
      redraw <- FALSE
    } else if (what == "pattern") {
      pat <- tp_pick(ev$value, unname(TP_STYLE_PATTERNS), "")
      if (nzchar(pat)) st$name[tips$Label] <- tp_style_pattern_names(tips, pat)
    } else if (what == "reset") {
      dr <- st$draw                                  # the drawing is not part of "names and groups"
      st <- tp_tree_style_default(tips, tr$ref_word); st$draw <- dr
    } else return()
    tree_style(tp_tree_style_fit(st, tips, tr$ref_word))
    if (redraw) tree_style_v(tree_style_v() + 1)
  })
  # ... kept in the results folder for the next tree
  tree_style_slow <- debounce(reactive(tree_style()), 1200)
  observe({
    st <- tree_style_slow()
    res <- isolate(rv$res)
    if (!is.null(st) && !is.null(res)) tp_tree_style_write(st, res$output_dir)
  })

  # ---- pictures to keep
  output$tree_export_card <- renderUI({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    tp_card(title = "Save the picture",
            sub = paste("For a paper, a thesis or a poster. SVG and PDF are drawn with lines and letters, so they are sharp at any size and need no dpi;",
                        "they open in Inkscape, Illustrator, PowerPoint and Word. PNG and TIFF are pictures of dots: choose their resolution - journals usually ask for 300 to 600 dpi."),
      div(class = "tp-grid2",
          div(selectInput("tree_exp_what", "What", TP_PICTURE_WHAT, width = "100%"),
              radioButtons("tree_exp_format", "Format", width = "100%", selected = "svg",
                           choiceNames = list(tagList(tags$b("SVG"), " - lines and letters, sharp at any size; you can still edit it"),
                                              tagList(tags$b("PDF"), " - lines and letters, for printing"),
                                              tagList(tags$b("PNG"), " - a picture of dots at the resolution below"),
                                              tagList(tags$b("TIFF"), " - a picture of dots (LZW-compressed), what many journals ask for")),
                           choiceValues = list("svg", "pdf", "png", "tiff")),
              selectInput("tree_exp_dpi", "Resolution of PNG and TIFF", stats::setNames(as.character(TP_PICTURE_DPI), paste(TP_PICTURE_DPI, "dpi")),
                          selected = "350", width = "100%")),
          div(div(class = "tp-row",
                  numericInput("tree_exp_w", "Width (cm)", 17.4, min = 3, max = 120, step = 0.1, width = "140px"),
                  numericInput("tree_exp_h", "Height (cm) - empty: fits the tree", NA, min = 3, max = TP_PICTURE_MAX_H, step = 0.1, width = "250px")),
              div(class = "tp-row tp-presets",
                  span(class = "tp-muted", "Width:"),
                  actionButton("tree_exp_w1", "1 journal column (8.5 cm)", class = "tp-mini-btn"),
                  actionButton("tree_exp_w2", "2 columns (17.4 cm)", class = "tp-mini-btn"),
                  actionButton("tree_exp_wa4", "A4 page (19 cm)", class = "tp-mini-btn")),
              numericInput("tree_exp_pt", "Text size (pt)", 8, min = 4, max = 24, step = 0.5, width = "140px"),
              radioButtons("tree_exp_bg", "Background", c("White" = "white", "See-through (transparent)" = "transparent"), inline = TRUE))),
      uiOutput("tree_exp_note"),
      div(class = "tp-actions",
          actionButton("tree_exp_save", "Save in the results folder", class = "tp-btn"),
          downloadButton("tree_exp_download", "Download", class = "tp-btn-ghost")),
      uiOutput("tree_exp_saved"))
  })
  observeEvent(input$tree_exp_w1, updateNumericInput(session, "tree_exp_w", value = 8.5))
  observeEvent(input$tree_exp_w2, updateNumericInput(session, "tree_exp_w", value = 17.4))
  observeEvent(input$tree_exp_wa4, updateNumericInput(session, "tree_exp_w", value = 19))
  # the picture as chosen; every value from the page is checked
  tree_exp <- reactive({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    st <- tree_style()
    what <- tp_pick(input$tree_exp_what, unname(TP_PICTURE_WHAT), "tree")
    format <- tp_pick(input$tree_exp_format, names(TP_PICTURE_FORMATS), "svg")
    dpi <- as.integer(tp_pick(input$tree_exp_dpi, as.character(TP_PICTURE_DPI), "350"))
    # sizes as typed: a size outside its range is reported, not quietly changed
    num1 <- function(v) { v <- suppressWarnings(as.numeric(v)); if (length(v) == 1) v else NA_real_ }
    w <- num1(input$tree_exp_w)
    pt_in <- num1(input$tree_exp_pt)
    pt_ok <- is.finite(pt_in) && pt_in >= 4 && pt_in <= 24
    pt <- if (pt_ok) pt_in else 8
    view <- tp_pick(input$tree_view, unname(TP_TREE_VIEWS), "phylogram")
    h_in <- num1(input$tree_exp_h)
    n_leg <- if (is.null(st)) 0 else NROW(tp_style_legend(st, tp_tree_style_for(st, tr$tips$Label)$key))
    h <- if (is.na(h_in)) tp_picture_height(what, nrow(tr$tips), view, pt, tp_clamp(w, 3, TP_PICTURE_MAX_W, 17.4), n_leg,
                                            tp_draw_fit(st$draw)$space) else h_in
    check <- tp_picture_check(format, w, h, dpi)
    if (check$ok && !pt_ok) check <- list(ok = FALSE, text = "The text size must be between 4 and 24 pt.", px = check$px)
    list(what = what, format = format, dpi = dpi, w = w, h = h, pt = pt, view = view,
         bg = tp_pick(input$tree_exp_bg, c("white", "transparent"), "white"),
         root = input$tree_root %||% "midpoint", boot = !isFALSE(input$tree_show_boot), style = st,
         name = tp_picture_name(rv$res$settings$output_prefix %||% "Sanger", tr$method, what, view, format, dpi),
         check = check)
  })
  output$tree_exp_note <- renderUI({
    x <- tree_exp()
    if (!x$check$ok) return(tp_banner(x$check$text, tone = "bad"))
    size <- sprintf("%s x %s cm", format(x$w), format(round(x$h, 1)))
    tp_banner(if (x$format %in% c("png", "tiff"))
      sprintf("%s at %d dpi = %s x %s pixels.", size, x$dpi, format(x$check$px[1], big.mark = ","), format(x$check$px[2], big.mark = ","))
      else sprintf("%s, drawn with lines and letters: sharp at any size (no dpi needed).", size),
      " File: ", tags$code(x$name), tone = "info")
  })
  draw_exp <- function(x, file) tp_tree_picture(rv$tree, file, x$what, x$format, x$w, x$h, x$dpi, x$bg, x$pt, x$view, x$root, x$boot, x$style)
  observeEvent(input$tree_exp_save, {
    x <- tree_exp(); res <- rv$res
    if (is.null(res)) return()
    if (!x$check$ok) { tree_saved(list(error = x$check$text, why = "size")); return() }
    f <- file.path(res$output_dir, x$name)
    if (file.exists(f) && !tp_file_writable(f)) f <- sub("(\\.[a-z]+)$", format(Sys.time(), "_%H%M%S\\1"), f)   # open in another program
    out <- withProgress(message = "Saving the picture ...", value = 0.5,
                        tryCatch({ draw_exp(x, f); list(file = f) }, error = function(e) list(error = conditionMessage(e))))
    tree_saved(out)
  })
  # a "too big" message goes away once the size is changed
  observeEvent(tree_exp(), if (identical(tree_saved()$why, "size")) tree_saved(NULL), ignoreInit = TRUE)
  output$tree_exp_saved <- renderUI({
    s <- tree_saved()
    if (is.null(s)) return(NULL)
    if (!is.null(s$error)) return(tp_banner(tags$b("The picture could not be saved. "), s$error, tone = "bad"))
    res <- rv$res
    tp_banner(tags$b("Saved: "), basename(s$file), sprintf(" (%s KB) in the results folder. ", format(round(file.size(s$file) / 1024), big.mark = ",")),
              if (tp_can_open(s$file, res$output_dir)) tp_open_btn(s$file, "Open", "tp-mini-btn") else tp_open_btn(res$output_dir, "Open the results folder", "tp-mini-btn"),
              tone = "ok")
  })
  output$tree_exp_download <- downloadHandler(
    filename = function() tree_exp()$name,
    content = function(file) {
      x <- tree_exp()
      if (!x$check$ok) stop(x$check$text)
      draw_exp(x, file)
    })
  output$tree_conservation <- renderPlot({
    tr <- rv$tree
    req(tr, is.null(tr$error))
    print(tp_plot_conservation(tr$aln))
  }, res = 96)

  output$tree_lessons <- renderUI({
    tp_card(title = "How to read a tree",
            lapply(TP_TREE_LESSONS, function(l) tags$details(class = "tp-lesson", tags$summary(l$title), div(tp_lesson_body(l$paras)))),
            quiz_ui(900L, TP_TREE_QUIZ))
  })

  # ---------------------------------------------------------------- leaving
  TP$sessions <- (TP$sessions %||% 0) + 1
  session$onSessionEnded(function() {
    TP$sessions <- TP$sessions - 1
    if (!isTRUE(getOption("taxapeak.autostop"))) return()
    # the last tab was closed: stop TaxaPeak, unless a run is still working
    later::later(function() {
      if (TP$sessions <= 0 && !(!is.null(TP$run) && TP$run$p$is_alive())) shiny::stopApp()
    }, delay = 6)
  })
}
