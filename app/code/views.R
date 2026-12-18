# =============================================================================
#  TaxaPeak - turning results into the tables, tiles and charts on screen.
#  Plain functions (no Shiny inside), so tests/test_app.R can check them.
# =============================================================================

tp_esc <- function(x) htmltools::htmlEscape(ifelse(is.na(x), "", as.character(x)))
tp_pill_html <- function(text, tone) sprintf('<span class="tp-pill %s">%s</span>', tp_class_safe(tone), tp_esc(text))
# whole numbers from results are shown as numbers or not at all - never as text that a page could run
tp_int <- function(x) { v <- suppressWarnings(as.numeric(x)); ifelse(is.na(v), "-", formatC(v, format = "f", digits = 0, big.mark = "")) }
tp_num <- function(x, digits = 1) {
  v <- suppressWarnings(as.numeric(x))
  ifelse(is.na(v), "-", formatC(v, format = "f", digits = digits))
}

# ---- Files page ----------------------------------------------------------------
tp_status_tone <- function(status) {
  ifelse(status == "Used", "ok",
  ifelse(status == "Negative control", "info",
  ifelse(grepl("duplicate|better|Not chosen", status), "grey",
  ifelse(status == "Left out by you", "warn", "bad"))))
}
tp_status_label <- function(status) {
  out <- status
  out[status == "Used"] <- "Will be used"
  out[status == "Skipped: duplicate copy"] <- "Duplicate copy - skipped"
  out[status == "Skipped: name not recognised"] <- "Name not understood"
  out[status == "Not chosen"] <- "Not chosen"
  out
}

# ---- Files page: your own choice of forward and reverse reads --------------------
# state of one sample row: list(text, tone). `dirs`: the directions it has a read for
tp_choice_state <- function(entry, dirs) {
  if (!entry$use) return(list(text = "left out", tone = "warn"))
  if (!length(dirs)) return(list(text = "no read", tone = "bad"))
  one <- if (length(dirs) == 1) if (dirs == "F") " - forward only" else " - reverse only" else ""
  if (identical(entry$F, "auto") && identical(entry$R, "auto")) list(text = paste0("automatic", one), tone = if (nzchar(one)) "warn" else "grey")
  else list(text = paste0("your choice", one), tone = if (nzchar(one)) "warn" else "info")
}

# Words for one read in a dropdown. `quality`: data.frame(Rel_Path, Good, QV) or NULL
tp_choice_label <- function(files, j, row, quality = NULL) {
  f <- files[j, ]
  what <- if (f$Status != "Used" || is.na(f$Direction)) "name not understood" else {
    d <- if (f$Direction == "F") "forward" else "reverse"
    if (identical(f$Pair_Key, row$Key)) d else sprintf("%s of sample %s", d, f$Sample_ID)
  }
  where <- if (!identical(f$Folder, row$Folder)) paste0(" - in ", basename(f$Folder)) else ""
  q <- if (!is.null(quality)) quality[match(f$Rel_Path, quality$Rel_Path), , drop = FALSE] else NULL
  qual <- if (!is.null(q) && nrow(q) && !is.na(q$Good)) sprintf(" - %s good bases, Q%s", tp_int(q$Good), tp_int(q$QV)) else ""
  sprintf("%s  (%s%s%s)", f$File, what, where, qual)
}

# The "Automatic" entry says what automatic means for this sample and direction.
# `taken`: reads you chose anywhere - they are no longer automatic for any sample.
tp_choice_auto_label <- function(files, row, d, quality = NULL, taken = character(0)) {
  j <- which(files$Status == "Used" & files$Pair_Key == row$Key & files$Direction == d & !files$Rel_Path %in% taken)
  if (!length(j)) return("Automatic: none left")
  if (length(j) == 1) {
    q <- if (!is.null(quality)) quality[match(files$Rel_Path[j], quality$Rel_Path), , drop = FALSE] else NULL
    qual <- if (!is.null(q) && nrow(q) && !is.na(q$Good)) sprintf("  (%s good bases)", tp_int(q$Good)) else ""
    return(paste0("Automatic: ", files$File[j], qual))
  }
  sprintf("Automatic: the better of %d reads", length(j))
}

# The whole file name(s) behind "Automatic", for the line under a dropdown
tp_choice_auto_files <- function(files, row, d, taken = character(0)) {
  j <- which(files$Status == "Used" & files$Pair_Key == row$Key & files$Direction == d & !files$Rel_Path %in% taken)
  if (!length(j)) return("")
  if (length(j) == 1) return(files$File[j])
  paste("the better of:", paste(files$File[j], collapse = " / "))
}
# The line under a dropdown: the whole name of the read it shows
tp_choice_file_text <- function(file, d) if (nzchar(file)) file else if (d == "F") "no forward read" else "no reverse read"

# What the page needs to show after a change: every row of the table, and where every read now is.
# `checks`: the sequence check of each sample (named by pair key; list(text, tone)), or NULL before the traces are read
tp_choice_rows_info <- function(files, choice, quality = NULL, own = NULL, checks = NULL) {
  rows <- tp_choice_rows(files, own)
  res <- tp_choice_resolve(files, choice, own)
  taken <- res$assign$Rel_Path[res$assign$How == "your choice"]
  info <- lapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]; e <- tp_choice_entry(choice, row$Key)
    dirs <- unique(res$assign$Direction[res$assign$Key == row$Key])
    st <- tp_choice_state(e, dirs)
    if (!length(dirs) && e$use && identical(e$F, "auto") && identical(e$R, "auto"))   # all its reads went to other samples
      st <- list(text = "reads used elsewhere", tone = "grey")
    ck <- tp_choice_check_cell(checks, row$Key, e$use, dirs)
    list(row = i, text = st$text, tone = st$tone, use = e$use,
         changedF = !identical(e$F, "auto"), changedR = !identical(e$R, "auto"),
         autoF = tp_choice_auto_label(files, row, "F", quality, taken), autoR = tp_choice_auto_label(files, row, "R", quality, taken),
         autoFileF = tp_choice_auto_files(files, row, "F", taken), autoFileR = tp_choice_auto_files(files, row, "R", taken),
         check = ck$text, checkTone = ck$tone)
  })
  wh <- tp_choice_where(files, res, rows, tp_unique_names(rows$Sample_ID, rows$Folder))
  free <- tp_pair_free(files)
  list(rows = info, placed_n = sum(files$Rel_Path[free] %in% taken),
       where = lapply(free, function(j) list(i = j, text = unname(wh[files$Rel_Path[j]]), placed = files$Rel_Path[j] %in% taken)))
}

tp_choice_check_cell <- function(checks, key, use, dirs) {
  if (!use) return(list(text = "", tone = "grey"))
  if (is.null(checks)) return(list(text = "read the traces to check", tone = "grey"))
  if (length(dirs) < 2) return(list(text = "one read only", tone = "grey"))
  ck <- checks[[key]]
  if (is.null(ck)) list(text = "-", tone = "grey") else list(text = ck$text, tone = ck$tone)
}

# One <select> for one sample and direction. Values: "auto", "none", "c<row of files>".
# A pair you made has no "Automatic" (its reads come from your ticks).
tp_choice_select <- function(files, i, row, d, entry, cands, quality = NULL, auto_label = NULL, auto_file = NULL) {
  cur <- entry[[d]]
  own <- tp_is_own(row$Key)
  auto_file <- auto_file %||% tp_choice_auto_files(files, row, d)
  opt <- function(value, label, selected, file) tags$option(value = value, selected = if (selected) NA else NULL,
                                                             title = label, `data-file` = file, label)
  shown <- if (identical(cur, "auto") && !own) auto_file else if (identical(cur, "none")) "" else
    basename(cur %||% "")
  sel <- tags$select(`data-choice-row` = i, `data-choice-what` = d, disabled = if (!entry$use) NA else NULL,
              class = if (!identical(cur, "auto")) "changed" else NULL,
              `aria-label` = sprintf("%s read of sample %s", if (d == "F") "Forward" else "Reverse", row$Sample_ID),
              if (!own) opt("auto", auto_label %||% tp_choice_auto_label(files, row, d, quality), identical(cur, "auto"), auto_file),
              lapply(cands, function(j) opt(paste0("c", j), tp_choice_label(files, j, row, quality), identical(cur, files$Rel_Path[j]), files$File[j])),
              opt("none", if (d == "F") "None - no forward read" else "None - no reverse read", identical(cur, "none"), ""))
  tagList(sel, div(class = "tp-choice-file", `data-choice-file` = paste0(i, d), tp_choice_file_text(shown, d)))
}

tp_choice_table <- function(files, choice, quality = NULL, own = NULL, checks = NULL) {
  rows <- tp_choice_rows(files, own)
  shown <- tp_unique_names(rows$Sample_ID, rows$Folder)    # the folder is added where two samples have the same name
  info <- tp_choice_rows_info(files, choice, quality, own, checks)$rows
  body <- lapply(seq_len(nrow(rows)), function(i) {
    row <- rows[i, ]; inf <- info[[i]]
    e <- tp_choice_entry(choice, row$Key)
    cands <- tp_choice_offer(files, row, e)
    own_row <- tp_is_own(row$Key)
    tags$tr(class = paste(c(if (!e$use) "off", if (own_row) "own"), collapse = " "), `data-choice-tr` = i, `data-id` = tolower(row$Sample_ID),
            `data-find` = tolower(paste(row$Sample_ID, row$Group, basename(row$Folder))),
            tags$td(class = "use", tags$input(type = "checkbox", `data-choice-row` = i, `data-choice-what` = "use",
                                              checked = if (e$use) NA else NULL,
                                              `aria-label` = paste("Use sample", row$Sample_ID))),
            tags$td(div(class = "tp-name-line", tags$b(class = "tp-sample-name", shown[i]),
                        if (own_row) span(class = "tp-own-tag", "pair you made")),
                    div(class = "tp-choice-where", title = row$Folder,
                        paste(c(if (!row$Group %in% c("All", "(top folder)", "")) row$Group, basename(row$Folder)), collapse = " - ")),
                    if (own_row) div(class = "tp-own-actions",
                      tags$button(type = "button", class = "tp-mini-btn", `data-choice-rename` = i,
                                  `aria-label` = paste("Rename the pair", row$Sample_ID), "Rename"),
                      tags$button(type = "button", class = "tp-mini-btn danger", `data-choice-remove` = i,
                                  `aria-label` = paste("Delete the pair", row$Sample_ID), "Delete")),
                    if (own_row) div(class = "tp-rename", `data-rename-box` = i, hidden = NA,
                      div(class = "tp-rename-reads",
                          span(class = "tp-dir f", "F"), span(if (identical(e$F, "none")) "no forward read" else basename(e$F %||% "")), tags$br(),
                          span(class = "tp-dir r", "R"), span(if (identical(e$R, "none")) "no reverse read" else basename(e$R %||% ""))),
                      tags$input(type = "text", class = "form-control", value = row$Sample_ID, maxlength = 40,
                                 `data-rename-input` = i, `aria-label` = paste("New name for", row$Sample_ID)),
                      tags$button(type = "button", class = "tp-mini-btn", `data-rename-save` = i, "Save"),
                      tags$button(type = "button", class = "tp-mini-btn", `data-rename-cancel` = i, "Cancel"),
                      div(class = "tp-rename-msg", `data-rename-msg` = i))),
            tags$td(tp_choice_select(files, i, row, "F", e, cands, quality, inf$autoF, inf$autoFileF)),
            tags$td(tp_choice_select(files, i, row, "R", e, cands, quality, inf$autoR, inf$autoFileR)),
            tags$td(class = "tp-check-cell", span(class = paste("tp-check", inf$checkTone), `data-choice-check` = i, inf$check)),
            tags$td(span(class = paste("tp-pill", inf$tone), `data-choice-state` = i, inf$text)))
  })
  div(class = "tp-scroll tp-choice-wrap",
      tags$table(class = "tp-table tp-choice",
                 tags$thead(tags$tr(tags$th("Use"), tags$th("Sample"), tags$th("Forward read"), tags$th("Reverse read"),
                                    tags$th("Do F and R match?"), tags$th(""))),
                 tags$tbody(body)))
}

# The list of every read with a tick box, for making pairs yourself. Reads you have already
# placed in a sample (`placed`: their Rel_Path) are hidden until "show them" is ticked.
tp_pair_list <- function(files, where, quality = NULL, placed = character(0), names = NULL, tp_reads = NULL) {
  free <- tp_pair_free(files)
  q <- if (!is.null(quality)) quality[match(files$Rel_Path[free], quality$Rel_Path), , drop = FALSE] else NULL
  body <- lapply(seq_along(free), function(k) {
    j <- free[k]; f <- files[j, ]
    tr <- if (!is.null(tp_reads)) match(f$Rel_Path, tp_reads$Rel_Path) else NA
    read_as <- if ((f$Status != "Used" || is.na(f$Direction)) && !is.na(tr))
      tagList(span(class = "tp-muted", "not by the pipeline; TaxaPeak: "),
              sprintf("%s of sample %s", if (tp_reads$Direction[tr] == "F") "forward" else "reverse", tp_reads$Sample_ID[tr])) else
      if (f$Status != "Used" || is.na(f$Direction)) span(class = "tp-bad", "name not understood") else
      sprintf("%s of sample %s", if (f$Direction == "F") "forward" else "reverse", {
        nmv <- if (!is.null(names)) unname(names[f$Pair_Key]) else NA_character_
        if (length(nmv) == 1 && !is.na(nmv)) nmv else f$Sample_ID })
    tags$tr(`data-pair-tr` = j, class = if (f$Rel_Path %in% placed) "placed" else NULL,
            `data-find` = tolower(paste(f$File, f$Folder, f$Sample_ID %||% "")),
            tags$td(class = "use", tags$input(type = "checkbox", `data-pair-tick` = j, `aria-label` = paste("Tick", f$File))),
            tags$td(class = "tp-pair-file", tags$b(f$File),
                    div(class = "tp-choice-where", title = f$Folder, basename(f$Folder))),
            tags$td(read_as),
            tags$td(span(`data-pair-where` = j, unname(where[f$Rel_Path]))),
            tags$td(class = "num", if (!is.null(q) && !is.na(q$Good[k])) sprintf("%s (Q%s)", tp_int(q$Good[k]), tp_int(q$QV[k])) else "-"))
  })
  n_placed <- sum(files$Rel_Path[free] %in% placed)
  tagList(
    div(class = "tp-pair-placed-line",
        tags$label(class = "tp-inline-check", tags$input(type = "checkbox", id = "pair_show_placed"),
                   span("Show the reads you have already placed (", span(id = "pair_placed_n", n_placed, .noWS = "outside"), ")", .noWS = "inside"))),
    div(class = "tp-scroll tp-choice-wrap tp-pair-wrap",
        tags$table(class = "tp-table tp-choice tp-pairs",
                   tags$thead(tags$tr(tags$th(""), tags$th("Read"), tags$th("Read by its name as"), tags$th("Now used as"),
                                      tags$th(class = "num", "Good bases"))),
                   tags$tbody(body))))
}

# Suggested pairs: each with its reads, how it was found, the sequence check, and Accept
tp_pair_suggest_box <- function(files, sug, checks = NULL, words = character(0)) {
  learned <- if (length(words)) div(class = "tp-learned",
    paste0("Learned from your pairs: ", paste(sprintf("%s = %s", names(words), ifelse(words == "F", "forward", "reverse")), collapse = ", "), ". "),
    tags$button(type = "button", class = "tp-link-btn inline action-button", id = "pair_forget", "Forget what was learned"))
  if (!nrow(sug)) return(div(class = "tp-suggest empty", learned))
  pair <- !is.na(sug$F) & !is.na(sug$R)
  items <- lapply(seq_len(nrow(sug)), function(i) {
    ck <- if (!is.null(checks)) checks[[i]] else NULL
    home <- if (is.na(sug$F[i])) sug$R[i] else sug$F[i]
    reads <- list(if (!is.na(sug$F[i])) tagList(span(class = "tp-dir f", "F"), span(files$File[sug$F[i]])),
                  if (pair[i]) tags$br(),
                  if (!is.na(sug$R[i])) tagList(span(class = "tp-dir r", "R"), span(files$File[sug$R[i]])))
    tags$li(class = paste("tp-suggest-item", if (!pair[i]) "single"),
            div(class = "tp-suggest-main",
                tags$b(sug$Name[i]), span(class = "tp-muted", paste0(" (", basename(files$Folder[home]), ")")),
                if (!pair[i]) span(class = "tp-own-tag", "one read"),
                div(class = "tp-suggest-reads", reads),
                div(class = "tp-muted", if (pair[i]) sprintf("Found by %s (%s / %s).", sug$How[i], sug$Word_F[i], sug$Word_R[i]) else
                      paste0(toupper(substr(sug$How[i], 1, 1)), substring(sug$How[i], 2), "."),
                    if (!is.null(ck)) span(class = paste("tp-check", ck$tone), paste0(" ", ck$text)))),
            tags$button(type = "button", class = "tp-mini-btn", `data-pair-accept` = i, "Accept"))
  })
  n_pair <- sum(pair); n_single <- sum(!pair)
  div(class = "tp-suggest",
      div(class = "tp-suggest-head",
          tags$b(sprintf("Suggested samples: %d pair%s%s", n_pair, if (n_pair == 1) "" else "s",
                         if (n_single) sprintf(", %d single read%s", n_single, if (n_single == 1) "" else "s") else "")),
          span(class = "tp-muted", " - reads that are in no sample yet, read by their names"),
          if (n_pair) tags$button(type = "button", class = "tp-btn tp-btn-small", `data-pair-accept` = "pairs", sprintf("Accept all %d pair%s", n_pair, if (n_pair == 1) "" else "s")),
          if (n_single) tags$button(type = "button", class = "tp-btn-ghost tp-btn-small", `data-pair-accept` = "all",
                                    if (n_pair) sprintf("Accept all, also the %d single read%s", n_single, if (n_single == 1) "" else "s") else
                                      sprintf("Accept all %d single read%s", n_single, if (n_single == 1) "" else "s"))),
      tags$ul(class = "tp-suggest-list", items),
      learned)
}

# How the file names were read: the ways of naming TaxaPeak found (folder by folder), whether the
# pipeline read the same, and - where TaxaPeak's reading pairs more reads - the button to use it.
# `ck`: tp_name_check(); `applied`: the folders whose reads use TaxaPeak's reading now.
tp_name_card <- function(ck, applied = character(0)) {
  if (is.null(ck) || is.null(ck$places)) return(NULL)
  cap <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
  plural <- function(n, word) sprintf("%d %s%s", n, word, if (n == 1) "" else "s")
  short <- function(x) if (nchar(x) > 34) paste0(substr(x, 1, 32), "...") else x
  ways <- ck$ways
  way_items <- if (!is.null(ways) && nrow(ways)) lapply(seq_len(nrow(ways)), function(i)
    tags$li(class = "tp-way",
            tags$b(cap(ways$text[i])),
            span(class = "tp-muted", sprintf(" - %s in %s, %s.", plural(ways$reads[i], "read"), plural(ways$folders[i], "folder"), plural(ways$pairs[i], "pair"))),
            div(class = "tp-way-ex", span(class = "tp-mono", title = ways$example_file[i], short(ways$example_file[i])),
                HTML(" &rarr; "), ways$example_reading[i])))
  pl <- ck$places
  better <- which(pl$better)
  n_reads <- sum(pl$reads); n_agree <- sum(pl$agree)
  status <- if (!length(better)) {
    if (n_reads > 0 && n_agree == n_reads)
      tp_banner(HTML(sprintf("&#10003; The pipeline read every name the way TaxaPeak reads it (%s).", plural(n_reads, "read"))), tone = "ok")
    else if (n_reads > 0)
      div(class = "tp-muted tp-way-note", sprintf("In %s TaxaPeak would put some reads together differently, but its reading pairs no more reads than the pipeline's, so the pipeline's reading is kept.",
                                                  plural(sum(pl$agree < pl$reads), "folder")))
  } else {
    todo <- better[!pl$place[better] %in% applied]
    done <- better[pl$place[better] %in% applied]
    tagList(
      if (length(todo)) div(class = "tp-banner warn tp-name-diff",
        div(class = "tp-name-diff-head",
            tags$b(sprintf("TaxaPeak reads the names in %s differently from the pipeline, and its reading pairs more reads:", plural(length(todo), "folder"))),
            if (length(todo) > 1) tags$button(type = "button", class = "tp-btn tp-btn-small", `data-name-use` = "all",
                                              sprintf("Use TaxaPeak's reading for all %d folders", length(todo)))),
        tags$ul(class = "tp-name-diff-list", lapply(utils::head(todo, 8), function(i)
          tags$li(div(class = "tp-name-diff-main",
                      tags$b(basename(pl$place[i])),
                      span(class = "tp-muted", paste0(" (", pl$place[i], ")")),
                      div(sprintf("TaxaPeak: %s; the pipeline: %s%s.", plural(pl$tp_pairs[i], "pair"), plural(pl$pipe_pairs[i], "pair"),
                                  if (pl$pipe_clash[i] > 0) sprintf(", %d reads in samples with two reads of one direction", pl$pipe_clash[i]) else "")),
                      div(class = "tp-name-diff-ex", lapply(strsplit(pl$examples[i], "\n", fixed = TRUE)[[1]], div))),
                  tags$button(type = "button", class = "tp-mini-btn", `data-name-use` = match(i, better), "Use TaxaPeak's reading")))),
        if (length(todo) > 8) div(class = "tp-muted", sprintf("... and %d more folders (the button above takes them all).", length(todo) - 8))),
      if (length(done)) tp_banner(
        sprintf("TaxaPeak's reading is used for %s (%s). The table of samples below shows it; a run uses it.", plural(length(done), "folder"),
                plural(sum(pl$reads[done]), "read")),
        tags$button(type = "button", class = "tp-link-btn inline", `data-name-undo` = "1", "Back to the pipeline's reading"), tone = "info"))
  }
  tp_card(title = "How the file names were read",
          sub = "TaxaPeak reads all the names of a folder together, finds how they are written, and checks the pipeline's reading against it.",
          if (length(way_items)) tags$ul(class = "tp-ways", way_items) else div(class = "tp-muted", "No way of naming was found that pairs reads."),
          status,
          if (isTRUE(ck$tp_only > 0)) div(class = "tp-muted tp-way-note", sprintf("%s the pipeline does not understand %s read by TaxaPeak: they are suggested as samples in 'Make pairs yourself' below.",
                                                                       plural(ck$tp_only, "read"), if (ck$tp_only == 1) "is" else "are")),
          if (ck$unread > 0) div(class = "tp-muted tp-way-note", sprintf("%s no way of naming. Tick %s in 'Make pairs yourself' below.",
                                                                       if (ck$unread == 1) "1 name fits" else sprintf("%d names fit", ck$unread), if (ck$unread == 1) "it" else "them")),
          div(class = "tp-help", "A name read wrongly? Tick the two reads of one sample in 'Make pairs yourself' and pair them: TaxaPeak learns from that pair and reads the other names of the folder the same way."))
}

# Good bases and mean quality of every read that can be chosen (read once, kept in `cache`)
tp_choice_quality <- function(E, files, S, cache, on_progress = function(i, n) NULL) {
  j <- which(files$Status %in% TP_CHOICE_FREE)
  out <- data.frame(Rel_Path = files$Rel_Path[j], Good = NA_real_, QV = NA_real_, stringsAsFactors = FALSE)
  for (k in seq_along(j)) {
    p <- files$Full_Path[j[k]]
    r <- if (exists(p, envir = cache, inherits = FALSE)) get(p, envir = cache, inherits = FALSE) else {
      x <- E$read_ab1(p); assign(p, x, envir = cache); x
    }
    if (isTRUE(r$ok)) {
      out$Good[k] <- E$quality_trim(r$seq, r$qv, S$trim_window, S$trim_qv)$length
      out$QV[k] <- round(mean(r$qv))
    }
    on_progress(k, length(j))
  }
  out
}
tp_scan_table <- function(files) {
  data.frame(
    File = tp_esc(files$File),
    Group = tp_esc(files$Group),
    Run = tp_esc(files$Run),
    Sample = tp_esc(files$Sample_ID),
    Read = ifelse(is.na(files$Direction), "", ifelse(files$Direction == "F", "forward", "reverse")),
    Status = tp_pill_html(tp_status_label(files$Status), tp_status_tone(files$Status)),
    stringsAsFactors = FALSE)
}

# ---- Settings page: "try your numbers" -----------------------------------------
tp_error_tone <- function(e) if (is.na(e)) "grey" else if (e > 10) "bad" else if (e > 5) "warn" else "ok"

# What do the numbers of a try mean? Returns list(tone, text).
tp_play_verdict <- function(yours, rec) {
  d_pass <- yours$Passed - rec$Passed
  d_spec <- yours$Species_Possible - rec$Species_Possible
  e_y <- yours$Errors_per_kb; e_r <- rec$Errors_per_kb
  d_err <- if (is.na(e_y) || is.na(e_r)) 0 else e_y - e_r
  if (yours$Passed == 0)
    return(list(tone = "bad", text = "With these numbers no sample passes. Go back towards the recommended numbers."))
  if (!is.na(e_y) && e_y > 10 && d_err > 0.05)
    return(list(tone = "bad", text = sprintf("Stop here. Hidden errors are now %.1f per 1,000 bases. Above 10, the errors alone lower the BLAST identity by more than 1 %% - enough to fall from species to genus.", e_y)))
  if (d_pass > 0 && d_spec < 0)
    return(list(tone = "warn", text = sprintf("%d more sample(s) pass, but %d fewer can reach a species name. More passes, worse science.", d_pass, -d_spec)))
  if (d_spec > 0 && d_err <= 0.5)
    return(list(tone = "ok", text = sprintf("%d more sample(s) could reach a species name, and the hidden errors did not rise. A reasonable choice, as long as every number stays inside its safe range.", d_spec)))
  if (d_pass > 0 && d_err > 0.5)
    return(list(tone = "warn", text = sprintf("%d more sample(s) pass, but the hidden errors rose from %.1f to %.1f per 1,000 bases. Check that the extra samples are worth it.", d_pass, e_r, e_y)))
  if (d_pass < 0 || d_spec < 0)
    return(list(tone = "warn", text = sprintf("Fewer samples get a result than with the recommended numbers (passed %+d, could reach species %+d).", d_pass, d_spec)))
  if (d_pass == 0 && d_spec == 0 && abs(d_err) < 0.05)
    return(list(tone = "info", text = "Nothing changed. A number that changes nothing is a sign to leave it alone."))
  list(tone = "info", text = "Only small changes. Look at the hidden errors and at 'could reach species' before you decide.")
}

tp_play_table <- function(yours, rec) {
  err <- function(r) span(class = paste("tp-pill", tp_error_tone(r$Errors_per_kb)), tp_num(r$Errors_per_kb))
  len <- function(r) if (is.na(r$Median_Length)) "-" else paste(r$Median_Length, "bp")
  row <- function(label, a, b) tags$tr(tags$td(label), tags$td(class = "num", a), tags$td(class = "num yours", b))
  div(class = "tp-scroll",
      tags$table(class = "tp-table",
                 tags$thead(tags$tr(tags$th(""), tags$th(class = "num", "Recommended"), tags$th(class = "num", "Your numbers"))),
                 tags$tbody(
                   row("Passed the quality check", sprintf("%d of %d", rec$Passed, rec$Samples), sprintf("%d of %d", yours$Passed, yours$Samples)),
                   row("... built from forward + reverse", rec$Merged_FR, yours$Merged_FR),
                   row("... built from one read", rec$Single_Read, yours$Single_Read),
                   row("Typical length", len(rec), len(yours)),
                   row("Hidden errors per 1,000 bases", err(rec), err(yours)),
                   row("Could reach a species name", rec$Species_Possible, yours$Species_Possible))))
}

# The chart of "the whole range of one number"
tp_sweep_plot <- function(id, res, current) {
  g <- TP_GUIDE[[id]]
  panels <- c("Samples", "Hidden errors per 1,000 bases")
  long <- rbind(
    data.frame(Value = res$Value, y = res$Passed, what = "Passed the quality check", panel = panels[1]),
    data.frame(Value = res$Value, y = res$Species_Possible, what = "Could reach a species name", panel = panels[1]),
    data.frame(Value = res$Value, y = res$Errors_per_kb, what = "Hidden errors", panel = panels[2]))
  long$panel <- factor(long$panel, levels = panels)
  long <- long[!is.na(long$y), ]
  limit <- data.frame(panel = factor(panels[2], levels = panels), y = 10)
  rng <- range(res$Value)
  shade <- list()
  if (rng[1] < g$safe[1]) shade <- c(shade, list(annotate("rect", xmin = -Inf, xmax = g$safe[1], ymin = -Inf, ymax = Inf, fill = "#E63946", alpha = 0.09)))
  if (rng[2] > g$safe[2]) shade <- c(shade, list(annotate("rect", xmin = g$safe[2], xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#E63946", alpha = 0.09)))
  ggplot(long, aes(x = Value, y = y, colour = what)) +
    shade +
    geom_hline(data = limit, aes(yintercept = y), linetype = 3, colour = "#C42A37") +
    geom_vline(xintercept = current, linetype = 2, colour = "grey35") +
    geom_line(linewidth = 1.1) + geom_point(size = 3) +
    facet_wrap(~panel, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c("Passed the quality check" = "#2F6FE0", "Could reach a species name" = "#D97B28",
                                   "Hidden errors" = "#2B2D42"), breaks = c("Passed the quality check", "Could reach a species name")) +
    scale_x_continuous(breaks = res$Value) +
    expand_limits(y = 0) +
    labs(x = g$label, y = NULL, colour = NULL,
         caption = "Red areas = outside the safe range.   Dashed line = your value.\nDotted line = 10 hidden errors per 1,000 bases (stop above it).") +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top", strip.text = element_text(face = "bold", hjust = 0),
          panel.grid.minor = element_blank(), plot.caption = element_text(colour = "grey35", hjust = 0))
}

# One sentence about the sweep: where is the best value?
tp_sweep_verdict <- function(id, res) {
  g <- TP_GUIDE[[id]]
  if (all(res$Passed == 0)) return("No sample passed with any of these values.")
  best <- res[res$Species_Possible == max(res$Species_Possible), , drop = FALSE]
  best <- best[order(best$Errors_per_kb, -best$Passed), , drop = FALSE]
  flat <- length(unique(res$Passed)) == 1 && length(unique(res$Species_Possible)) == 1
  if (flat) return("Every value gives the same result on these samples. A number that changes nothing is a sign to leave it alone.")
  v <- best$Value[1]
  txt <- sprintf("Most samples could reach a species name at %s (%d samples, %s hidden errors per 1,000 bases).",
                 format(v), best$Species_Possible[1], tp_num(best$Errors_per_kb[1]))
  if (nrow(best) > 1) txt <- paste0(txt, sprintf(" The values %s are equally good - that flat part is a plateau.", paste(format(sort(best$Value)), collapse = ", ")))
  if (!tp_is_safe(id, v)) txt <- paste(txt, "But this value is outside the safe range:", g$why)
  txt
}

# ---- Results page ----------------------------------------------------------------
tp_summary_counts <- function(res) {
  pairs <- res$pairs; id <- res$identification
  out <- list(samples = nrow(pairs), passed = sum(pairs$Pass), blast = !is.null(id) && nrow(id) > 0)
  if (out$blast) {
    conf <- table(factor(id$Confidence, levels = c("High", "Medium", "Low", "None")))
    out$species <- conf[["High"]]; out$genus <- conf[["Medium"]]; out$higher <- conf[["Low"]]; out$none <- conf[["None"]]
    out$blast_problems <- sum(!id$BLAST_Status %in% c("Success", "No hits"))
  }
  out
}

tp_names_table <- function(res) {
  id <- res$identification
  nm <- ifelse(is.na(id$Assigned_Name), "Not identified", id$Assigned_Name)
  italic <- id$Assigned_Rank %in% c("Species", "Genus") & !is.na(id$Assigned_Name)
  data.frame(
    Key = tp_esc(id$Sample_Key),
    Group = tp_esc(id$Group),
    Sample = tp_esc(id$Name %||% id$Sample_ID),
    Name = ifelse(italic, paste0("<i>", tp_esc(nm), "</i>"), tp_esc(nm)),
    Rank = tp_esc(id$Assigned_Rank),
    Confidence = tp_pill_html(id$Confidence, id$Confidence),
    Identity = tp_num(id$Best_Identity, 2),
    Cover = tp_num(id$Query_Cover, 0),
    Length = tp_int(id$Sequence_Length),
    Note = tp_esc(id$Note),
    stringsAsFactors = FALSE)
}

tp_qc_table <- function(res) {
  p <- res$pairs
  why <- ifelse(nzchar(p$Fail_Reason), p$Fail_Reason, p$Note)
  data.frame(
    Key = tp_esc(p$Sample_Key),
    Group = tp_esc(p$Group),
    Sample = tp_esc(p$Name %||% p$Sample_ID),
    Reads = tp_esc(p$Reads),
    Result = tp_pill_html(ifelse(p$Pass, "Passed", "Failed"), ifelse(p$Pass, "ok", "bad")),
    Built = tp_esc(sub(", reverse-complemented", "", p$Method)),
    Length = tp_int(p$Length),
    Overlap = tp_int(p$Overlap_bp),
    Corrected = tp_int(p$Bases_Corrected),
    Ambiguous = tp_num(p$Pct_Ambiguous, 1),
    Errors = tp_num(p$Errors_per_kb, 1),
    Why = tp_esc(why),
    stringsAsFactors = FALSE)
}

# Samples that failed only because they were too short - mostly samples of one read (no
# partner, or the partner was bad or did not overlap). Returns NULL or
# list(n, single, now, at = c(`700` = n, `600` = n, `500` = n))
tp_short_samples <- function(res) {
  p <- res$pairs
  if (is.null(p) || !nrow(p)) return(NULL)
  why <- as.character(p$Fail_Reason); why[is.na(why)] <- ""
  best <- suppressWarnings(as.numeric(sub("^Too short: best trimmed read ([0-9]+) bp.*$", "\\1", why)))
  fin <- suppressWarnings(as.numeric(sub("^Final sequence ([0-9]+) bp < [0-9]+ bp minimum for BLAST.*$", "\\1", why)))
  len <- ifelse(grepl("^Too short: best trimmed read", why), best, ifelse(grepl("^Final sequence [0-9]+ bp <", why), fin, NA))
  short <- !p$Pass & !is.na(len)
  if (!any(short)) return(NULL)
  now <- suppressWarnings(as.numeric(res$settings$min_single_read %||% NA))
  steps <- c(700, 600, 500); steps <- steps[is.na(now) | steps < now]
  list(n = sum(short), single = sum(short & p$Reads != "F + R"), now = now,
       at = stats::setNames(vapply(steps, function(v) sum(short & len >= v), 0), steps))
}
tp_short_hint <- function(res) {
  s <- tp_short_samples(res)
  if (is.null(s)) return(NULL)
  more <- if (length(s$at)) paste0(" Of these, ", paste(sprintf("%d would be long enough with a minimum of %s bp", s$at, names(s$at)), collapse = ", "),
                                   " (the other rules still apply).") else ""
  tp_banner(tags$b(sprintf("%d sample%s failed only because %s too short", s$n, if (s$n == 1) "" else "s", if (s$n == 1) "it was" else "they were")),
            sprintf(" (shorter than %s bp%s).", if (is.na(s$now)) "the minimum" else format(s$now),
                    if (s$single) sprintf("; %d of them had one usable read only", s$single) else ""),
            more, " The pipeline advises never to go below 500 bp (Janda & Abbott 2007); its PLAY_AROUND guide found 700 bp a reasonable choice for the swab data. ",
            tp_goto("settings", "Change the minimum length on Your numbers", "tp-link-btn inline"), " and run again: finished BLAST searches are reused.",
            tone = "info")
}

# The drawing of the tree (Tree page): arms of the cladogram, length of the arms, lines,
# spacing, names lined up, order of the branches, bootstrap numbers, scale bar
tp_draw_panel <- function(d, boot = FALSE) {
  tags$details(class = "tp-draw",
    tags$summary("Drawing: arms of the cladogram, length of the arms, lines, spacing, order"),
    div(class = "tp-draw-grid",
        div(radioButtons("tree_draw_arms", "Arms of the cladogram", TP_DRAW_ARMS, selected = d$arms, width = "100%"),
            checkboxInput("tree_draw_slant", "Slanted cladogram (V-shaped lines)", d$slant),
            div(class = "tp-help", "In a cladogram only the branching order counts, so the arm lengths are a choice of drawing.",
                "In a phylogram they are the amount of change and stay as they are; there the whole tree can only be made narrower.")),
        div(sliderInput("tree_draw_stretch", "Length of the arms (share of the width the names leave free)", min = 30, max = 100,
                        value = round(100 * d$stretch), step = 5, post = " %", width = "100%"),
            sliderInput("tree_draw_line", "Line width", min = 0.5, max = 4, value = d$line, step = 0.25, width = "100%"),
            sliderInput("tree_draw_space", "Space between the names", min = 0.6, max = 2, value = d$space, step = 0.1, post = " x", width = "100%")),
        div(selectInput("tree_draw_order", "Order of the branches", TP_DRAW_ORDER, selected = d$order, width = "100%"),
            if (boot) selectInput("tree_draw_boot", "Bootstrap numbers", TP_DRAW_BOOT, selected = as.character(d$boot_min), width = "100%"),
            checkboxInput("tree_draw_align", "Names lined up on the right, with dotted lines (phylogram)", d$align),
            checkboxInput("tree_draw_scale", "Scale bar (phylogram)", d$scale_bar),
            div(class = "tp-help", "The pictures you save and the PDF of the tree are drawn the same way."))))
}

# Samples for the "One sample" picker: label -> key
tp_sample_choices <- function(res) {
  p <- res$pairs; id <- res$identification
  nm <- rep("", nrow(p))
  if (!is.null(id) && nrow(id)) {
    m <- match(p$Sample_Key, id$Sample_Key)
    nm <- ifelse(is.na(m), "", ifelse(is.na(id$Assigned_Name[m]), "not identified", id$Assigned_Name[m]))
  }
  nm[!p$Pass] <- "failed the quality check"
  lab <- sprintf("%s  |  %s%s  |  %s", p$Sample_Key,
                 ifelse(p$Group == "All", "", paste0(p$Group, " / ")), p$Name %||% p$Sample_ID, nm)
  stats::setNames(p$Sample_Key, lab)
}

# The samples that deserve a look (the pipeline's own rules)
tp_review_table <- function(E, res) {
  out <- tryCatch(E$review_candidates(res$files, res$pairs, res$identification, res$settings), error = function(e) NULL)
  if (is.null(out) || !nrow(out)) return(NULL)
  kind <- c("1" = "Negative control", "2" = "Failed QC", "3" = "Low confidence", "4" = "Double peaks", "5" = "F and R disagree")
  tone <- c("1" = "bad", "2" = "bad", "3" = "warn", "4" = "warn", "5" = "info")
  out$Kind <- unname(kind[as.character(out$Priority)])
  out$Tone <- unname(tone[as.character(out$Priority)])
  out$Reason <- sub("^(NEGATIVE CONTROL|FAILED QC|LOW CONFIDENCE|DOUBLE PEAKS): ?", "", out$Reason)
  out
}

# Trace files of one sample: data.frame(Read, Path, File, Trim_Start, Trim_End, Raw_Length)
tp_sample_traces <- function(res, key) {
  p <- res$pairs[res$pairs$Sample_Key == key, , drop = FALSE]
  if (!nrow(p)) return(NULL)
  f <- res$files
  rows <- list()
  for (d in c("F", "R")) {
    path <- if (d == "F") p$Forward_Path[1] else p$Reverse_Path[1]
    if (is.null(path) || is.na(path) || !nzchar(path)) next
    i <- if (!is.null(f)) match(path, f$Full_Path) else NA
    rows[[length(rows) + 1]] <- data.frame(
      Read = if (d == "F") "forward" else "reverse", Path = path, File = basename(path),
      Trim_Start = if (is.na(i)) NA else f$Trim_Start[i], Trim_End = if (is.na(i)) NA else f$Trim_End[i],
      Raw_Length = if (is.na(i)) NA else f$Raw_Length[i], stringsAsFactors = FALSE)
  }
  if (length(rows)) do.call(rbind, rows) else NULL
}

# Height in pixels of one chromatogram (the pipeline draws 120 bases per row)
tp_trace_height <- function(raw_len) {
  rows <- if (is.na(raw_len)) 9 else ceiling(raw_len / 120)
  as.integer(max(360, rows * 118 + 90))
}

# Seconds -> words for the BLAST estimate
# NCBI's own estimate for a search (from the run's lines): a warning when it is far beyond
# the 30 minutes TaxaPeak waits per request
tp_rtoe_warning <- function(lines) {
  m <- regmatches(lines, regexpr("NCBI estimate ~[0-9]+ s", lines))
  if (!length(m)) return(NULL)
  sec <- max(as.numeric(gsub("[^0-9]", "", m)))
  if (sec < 1200) return(NULL)
  tp_banner(tags$b(sprintf("NCBI's queue is very long right now: NCBI estimates %s for one request.", tp_fmt_time(sec))),
            " TaxaPeak waits at most 30 minutes per request and then tries again, so this run can take hours. ",
            "Stop it and choose \"On this computer\" in step 2: the same 16S type-strain database, without the queue. ",
            "Searches that finished are kept.", tone = "warn")
}

tp_blast_estimate <- function(n_samples, batch = 10) {
  req <- ceiling(n_samples / batch)
  list(requests = req, text = sprintf("at most %d search request%s to NCBI (about %d-%d minutes).",
                                      req, if (req == 1) "" else "s", req * 1, req * 6))
}

# ---- Tree page: your names, colours and groups ---------------------------------------------------
# The editor below the tree. `order`: the labels in tree order (top to bottom). Every row and
# group is addressed by its number or key only; what the page sends back is checked in server.R.
tp_tree_style_box <- function(tips, style, order = tips$Label) {
  g <- style$groups
  keys <- unname(style$group[tips$Label])
  count <- vapply(g$Key, function(k) sum(keys == k, na.rm = TRUE), 0)
  own <- grepl("^u[0-9]+$", g$Key)
  group_rows <- lapply(seq_len(nrow(g)), function(i) {
    k <- g$Key[i]; none <- k == "none"
    div(class = paste("tp-style-group", if (none) "none"),
        tags$input(type = "color", value = tolower(g$Colour[i]), `data-style-colour` = k, title = "Choose the colour",
                   `aria-label` = paste("Colour of the group", g$Name[i]), disabled = if (none) NA else NULL),
        tags$input(type = "text", class = "form-control", value = g$Name[i], maxlength = 40, `data-style-gname` = k,
                   `aria-label` = "Name of the group", disabled = if (none) NA else NULL),
        span(class = "tp-muted tp-style-count", sprintf("%d sequence%s", count[i], if (count[i] == 1) "" else "s")),
        if (own[i]) tags$button(type = "button", class = "tp-mini-btn danger", `data-style-gdel` = k,
                                `aria-label` = paste("Delete the group", g$Name[i]), "Delete"))
  })
  opt <- function(id, label) tags$label(class = "tp-inline-check",
                                        tags$input(type = "checkbox", `data-style-opt` = id, checked = if (isTRUE(style$opts[[id]])) NA else NULL), label)
  options_sel <- function(sel) lapply(seq_len(nrow(g)), function(i) tags$option(value = g$Key[i], selected = if (identical(sel, g$Key[i])) NA else NULL, g$Name[i]))
  rows <- lapply(match(order, tips$Label), function(r) {
    lab <- tips$Label[r]
    tags$tr(`data-style-tr` = r,
            tags$td(class = "use", tags$input(type = "checkbox", `data-style-tick` = r, `aria-label` = paste("Tick", style$name[[lab]]))),
            tags$td(tags$input(type = "text", class = "form-control", value = style$name[[lab]], maxlength = TP_STYLE_NAME_MAX,
                               `data-style-name` = r, `aria-label` = paste("Name in the tree for", lab))),
            tags$td(tags$select(`data-style-group` = r, `aria-label` = paste("Group of", lab), options_sel(style$group[[lab]]))),
            tags$td(class = "tp-style-built", if (tips$Kind[r] == "ref") tags$em(lab) else lab))
  })
  tagList(
    div(class = "tp-style-groups",
        h4("Groups and their colours"),
        group_rows,
        div(class = "tp-row tp-style-add",
            tags$input(type = "text", class = "form-control", maxlength = 40, `data-style-newname` = "1", placeholder = "Name of a new group, e.g. Soil isolates",
                       `aria-label` = "Name of a new group"),
            tags$button(type = "button", class = "tp-btn-ghost tp-btn-small", `data-style-gadd` = "1", "Add the group"))),
    div(class = "tp-style-opts",
        opt("colour_names", "Colour the names"), opt("colour_branches", "Colour the branches of a group"),
        opt("dots", "A coloured dot at each tip"), opt("legend", "Legend in the picture"), opt("italic_refs", "Type strains in italics")),
    div(class = "tp-row tp-style-pattern",
        tags$label(`for` = "tp-style-pattern-sel", "Name every sequence as"),
        tags$select(id = "tp-style-pattern-sel", `data-style-pattern-sel` = "1",
                    lapply(seq_along(TP_STYLE_PATTERNS), function(i) tags$option(value = TP_STYLE_PATTERNS[[i]], names(TP_STYLE_PATTERNS)[i]))),
        tags$button(type = "button", class = "tp-btn-ghost tp-btn-small", `data-style-pattern` = "1", "Name them all")),
    div(class = "tp-scroll tp-style-wrap",
        tags$table(class = "tp-table tp-style-table",
                   tags$thead(tags$tr(tags$th(tags$input(type = "checkbox", `data-style-tickall` = "1", `aria-label` = "Tick all")),
                                      tags$th("Name in the tree"), tags$th("Group"), tags$th("Built as"))),
                   tags$tbody(rows))),
    div(class = "tp-row tp-style-bulk",
        span("Put the ticked sequences into"),
        tags$select(`data-style-bulk-group` = "1", `aria-label` = "Group for the ticked sequences", options_sel(NULL)),
        tags$button(type = "button", class = "tp-btn tp-btn-small", `data-style-bulk` = "1", "Put them in"),
        tags$button(type = "button", class = "tp-link-btn", `data-style-reset` = "1", "Back to the names and groups the tree was built with")))
}
