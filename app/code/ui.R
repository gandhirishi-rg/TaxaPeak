# =============================================================================
#  TaxaPeak - the pages. (ASCII only; symbols are written as HTML entities.)
# =============================================================================

# ---- small building blocks -----------------------------------------------------
tp_card <- function(..., title = NULL, sub = NULL, class = "") {
  div(class = paste("tp-card", class),
      if (!is.null(title)) h3(class = "tp-card-title", title),
      if (!is.null(sub)) p(class = "tp-card-sub", sub),
      ...)
}
tp_tile <- function(value, label, tone = "") {
  div(class = paste("tp-tile", tone), div(class = "tp-tile-num", value), div(class = "tp-tile-lab", label))
}
tp_pill <- function(text, tone = "grey") span(class = paste("tp-pill", tone), text)
tp_goto <- function(page, label, class = "tp-btn") {
  tags$button(type = "button", class = class, `data-goto` = page, label)
}
tp_open_btn <- function(path, label, class = "tp-btn-ghost") {
  tags$button(type = "button", class = class, `data-open` = path, label)
}
tp_banner <- function(..., tone = "info") div(class = paste("tp-banner", tone), ...)
tp_head <- function(step, title, text) {
  div(class = "tp-head", if (!is.null(step)) div(class = "tp-step-label", step), h1(title), p(text))
}
tp_slider <- function(id, S) {
  g <- TP_GUIDE[[id]]
  div(class = "tp-slider",
      sliderInput(paste0("s_", id), g$label, min = g$min, max = g$max, value = tp_slider_value(S, id),
                  step = g$step, width = "100%"),
      uiOutput(paste0("hint_", id)))
}
tp_arrow <- function() HTML("&nbsp;&rarr;")

# One lesson of the script as a yellow note
tp_lesson_body <- function(paras) {
  lapply(paras, function(p) {
    if (startsWith(p, ">")) tags$pre(class = "tp-code", sub("^>\\s?", "", p)) else tags$p(p)
  })
}
tp_lesson_note <- function(l, kicker = "Lesson") {
  div(class = "tp-note", div(class = "tp-note-kicker", kicker), h4(l$title), tp_lesson_body(l$paras))
}

# ---- the side menu -------------------------------------------------------------------
tp_nav <- function() {
  item <- function(page, dot, label) tags$a(`data-goto` = page, href = "#", span(class = "tp-dot", dot), span(label))
  tags$nav(class = "tp-nav", `aria-label` = "Steps",
           item("start", HTML("&#8962;"), "Start"),
           item("files", "1", "Your files"),
           item("settings", "2", "Your numbers"),
           item("run", "3", "Run"),
           item("results", "4", "Results"),
           item("tree", "5", "Tree"),
           div(class = "tp-nav-sep"),
           item("learn", "?", "Learn"))
}

# ---- pages -----------------------------------------------------------------------------
tp_page_start <- function() {
  div(class = "tp-page",
    div(class = "tp-hero",
        tags$img(src = "logo.svg", alt = "TaxaPeak logo"),
        div(h1(HTML("Taxa<span>Peak</span>")),
            div(class = "tp-lead", "From chromatogram peaks to the name of your bacterium."),
            p("Give it the .ab1 files from Sanger sequencing of the 16S gene. It trims the reads, joins forward and reverse,",
              "BLASTs them against NCBI's 16S type strains, and gives each sample a careful name. It explains every step while it works.",
              "It runs on this computer - BLAST included - and your files stay here."))),
    div(class = "tp-how",
        div(div(class = "tp-num", "1"), tags$b("Choose your files"), span("Point to the folder with your .ab1 files.")),
        div(div(class = "tp-num", "2"), tags$b("Choose your numbers"), span("Try the settings. Stop signs show how far is safe.")),
        div(div(class = "tp-num", "3"), tags$b("Run"), span("TaxaPeak works; you read the lesson for each step.")),
        div(div(class = "tp-num", "4"), tags$b("Read the results"), span("Names, charts, traces, a family tree, and an Excel report."))),
    div(class = "tp-grid2",
        div(tp_card(title = "Is everything ready?", uiOutput("start_checks"),
                    div(class = "tp-actions", actionButton("test_ncbi", "Test the connection to NCBI", class = "tp-btn-ghost")),
                    uiOutput("ncbi_test_result"))),
        div(tp_card(title = "Tell NCBI who you are",
                    sub = "NCBI lets programs use BLAST for free and asks for an e-mail address, so they can write to you if something goes wrong. The API key is optional; it makes the taxonomy look-ups faster.",
                    textInput("ncbi_email", "Your e-mail", value = Sys.getenv("NCBI_EMAIL", ""), width = "100%",
                              placeholder = "name@university.edu"),
                    # the saved key is never sent to the page: the field starts empty
                    passwordInput("ncbi_key", "NCBI API key (optional)", value = "", width = "100%",
                                  placeholder = "leave empty to keep the saved key"),
                    uiOutput("ncbi_key_state"),
                    checkboxInput("ncbi_remember", "Remember on this computer (saved in your personal .Renviron file, never in the TaxaPeak folder)", TRUE, width = "100%"),
                    div(class = "tp-actions", actionButton("save_ncbi", "Save", class = "tp-btn-ghost"), uiOutput("ncbi_saved", inline = TRUE))))),
    div(class = "tp-actions end",
        tp_goto("results", "Open earlier results", "tp-btn-ghost"),
        tp_goto("files", tagList("Choose my files", tp_arrow()), "tp-btn big"))
  )
}

tp_page_files <- function(S) {
  browse <- function(id) if (tp_can_browse()) actionButton(id, "Browse ...", class = "tp-btn-ghost") else NULL
  div(class = "tp-page",
    tp_head("Step 1", "Your files", "Show TaxaPeak the folder with your .ab1 files. Sub-folders are searched too. Nothing is changed in that folder."),
    tp_card(title = "Where are your .ab1 files?",
            div(class = "tp-row",
                div(class = "tp-grow", textInput("input_dir", NULL, value = "", width = "100%", placeholder = "For example  D:/Sequencing/Input")),
                browse("browse_in"),
                actionButton("scan", "Look at my files", class = "tp-btn")),
            div(class = "tp-help", "Tip: in File Explorer, click the address bar, copy the path and paste it here."),
            uiOutput("scan_message")),
    uiOutput("scan_tiles"),
    uiOutput("name_card"),
    uiOutput("pair_card"),
    uiOutput("choice_card"),
    uiOutput("scan_table_card"),
    tp_card(
      tags$details(class = "tp-more",
        tags$summary("Options: duplicate copies, groups, pairing, negative controls"),
        div(style = "margin-top: 14px;",
          checkboxInput("opt_dupes", "Skip exact copies of the same file (recommended - a copy counted twice doubles a species in your charts)", isTRUE(S$remove_duplicates), width = "100%"),
          checkboxInput("opt_groups", "Compare the top-level folders as groups (for example '20 degrees' and 'room temperature')", S$group_level > 0, width = "100%"),
          radioButtons("opt_pair", "Pair forward and reverse reads", width = "100%",
                       choices = c("only when they are in the same folder (safe - sample numbers are often re-used between runs)" = "folder",
                                   "across the whole group" = "all"),
                       selected = S$pair_within),
          textInput("control_pattern", "Negative controls: file names that start like this (regular expression)", value = S$control_pattern, width = "100%"),
          div(class = "tp-help", "The pipeline's own name patterns: ",
              tags$code("F08..."), ", ", tags$code("60F..."), ", ", tags$code("..._PCR_A2_27F_..."), ", ", tags$code("A2_27F"),
              ". TaxaPeak reads other names folder by folder (see 'How the file names were read'); reads it cannot place are suggested or ticked in 'Make pairs yourself'."),
          div(class = "tp-actions", actionButton("apply_patterns", "Apply", class = "tp-btn-ghost"), uiOutput("pattern_message", inline = TRUE))))),
    tp_card(title = "Where should the results go?",
            sub = "A new folder is fine. A finished BLAST search is saved there, so a second run does not search again.",
            div(class = "tp-row",
                div(class = "tp-grow", textInput("output_dir", NULL, value = "", width = "100%", placeholder = "For example  D:/Sequencing/Output")),
                browse("browse_out"))),
    div(class = "tp-actions end",
        tp_goto("start", "Back", "tp-btn-ghost"),
        tp_goto("settings", tagList("Next: your numbers", tp_arrow()), "tp-btn big"))
  )
}

tp_page_settings <- function(S) {
  qc <- names(TP_GUIDE)[vapply(TP_GUIDE, function(g) g$group == "qc", TRUE)]
  sweep_choices <- stats::setNames(qc, vapply(qc, function(id) TP_GUIDE[[id]]$label, ""))
  div(class = "tp-page",
    tp_head("Step 2", "Your numbers",
            "Every number is a trade between how many samples get a result and how far you can trust each result. The recommended numbers are already set. Play if you like - the stop signs tell you when you have gone too far."),
    tp_card(title = "Trimming the ends", class = "tp-trim-card",
            sub = "The start and the end of every Sanger read are messy. This decides how much is cut away. Below, the trace of each read shows where these numbers cut it.",
            div(class = "tp-grid2 tp-trim-sliders", tp_slider("trim_qv", S), tp_slider("trim_window", S)),
            div(class = "tp-trace-box",
                h4(class = "tp-trace-title", "Look at the traces"),
                p(class = "tp-help", style = "margin-top: 0;",
                  "Choose a sample and look at the start and the end of each read. Messy, low or overlapping peaks should be in the grey part that is cut away; ",
                  "clean, separate peaks should be kept. Move a number above and the cut moves with it."),
                uiOutput("trace_controls"),
                div(id = "tp-trace-view", class = "tp-trace-view"),
                div(class = "tp-trace-legend", `aria-hidden` = "true",
                    span(span(class = "tp-sw A"), "A"), span(span(class = "tp-sw C"), "C"),
                    span(span(class = "tp-sw G"), "G"), span(span(class = "tp-sw T"), "T"),
                    span(span(class = "tp-sw cut"), "cut away with your numbers"),
                    span(span(class = "tp-sw yours"), "your cut"),
                    span(span(class = "tp-sw rec"), "where the recommended numbers cut"),
                    span("bars: quality of each base (Q20 = 1 error in 100, Q30 = 1 in 1,000)")),
                uiOutput("trace_join"))),
    div(class = "tp-grid2",
      div(
        tp_card(title = "Length", tp_slider("min_length", S)),
        tp_card(title = "Joining forward and reverse", tp_slider("min_overlap", S), tp_slider("min_overlap_identity", S)),
        tp_card(title = "Double peaks", tp_slider("max_ambiguous_pct", S)),
        tp_card(title = "BLAST",
                radioButtons("s_where", "Where BLAST runs", width = "100%", selected = "local",
                             choiceNames = list(
                               tagList(tags$b("On this computer"), " - NCBI's own BLAST+ program with NCBI's 16S type-strain database: seconds, no queue."),
                               tagList(tags$b("At NCBI"), " over the internet - every database, but each search waits in NCBI's public queue (minutes; at busy times hours).")),
                             choiceValues = list("local", "ncbi")),
                uiOutput("blast_local_box"),
                selectInput("s_database", "Database",
                            c("16S rRNA, type strains only (best for naming bacteria)" = "16S",
                              "core_nt (most of GenBank - at NCBI only)" = "core_nt",
                              "nt (all of GenBank - at NCBI only, slowest)" = "nt"), selected = S$blast_database, width = "100%"),
                uiOutput("db_hint"),
                uiOutput("type_only_box"),
                checkboxInput("s_exclude_uncultured", "Ignore hits named 'uncultured' or 'unidentified'", isTRUE(S$exclude_uncultured), width = "100%"),
                tp_slider("min_query_cover", S), tp_slider("blast_max_hits", S)),
        tp_card(title = "Naming rules", sub = "These decide how precise a name may be. They are applied after BLAST.",
                tp_slider("id_species", S), tp_slider("id_genus", S), tp_slider("tie_margin", S)),
        div(class = "tp-actions", actionButton("reset_defaults", "Back to the recommended numbers", class = "tp-btn-ghost"))
      ),
      div(class = "tp-sticky",
        tp_card(title = "Try your numbers",
                sub = "No BLAST, no waiting: TaxaPeak trims and joins some of your samples with your numbers and with the recommended ones.",
                div(class = "tp-row",
                    selectInput("play_n", "Samples to try", c("30 samples (fast)" = 30, "60 samples" = 60, "All samples (slower)" = Inf),
                                selected = 30, width = "210px"),
                    actionButton("play_try", "Try these numbers", class = "tp-btn")),
                uiOutput("play_result")),
        tp_card(title = "See the whole range of one number",
                sub = "Which value is best? Try several at once and look for the peak - and for the point where nothing improves any more.",
                div(class = "tp-row",
                    selectInput("sweep_setting", "Number to explore", sweep_choices, width = "270px"),
                    actionButton("sweep_go", "Show me", class = "tp-btn-ghost")),
                uiOutput("sweep_result")),
        div(class = "tp-note",
            div(class = "tp-note-kicker", "Five golden rules"),
            tags$ol(style = "margin:0; padding-left: 20px;",
                    tags$li("Change one number at a time."),
                    tags$li("Judge your numbers on the quality figures, not on the names you get. Choose them before you look at the species list."),
                    tags$li("Stop when the results stop improving, when you reach a published limit, or when the hidden errors start to rise."),
                    tags$li("Write down what you used. TaxaPeak saves it with every run."),
                    tags$li("If no number helps, the problem is the sample. Sequence it again.")))
      )
    ),
    div(class = "tp-actions end",
        tp_goto("files", "Back", "tp-btn-ghost"),
        tp_goto("run", tagList("Next: run", tp_arrow()), "tp-btn big"))
  )
}

tp_page_run <- function() {
  div(class = "tp-page",
    tp_head("Step 3", "Run", "TaxaPeak now runs the pipeline with your files and your numbers. You can read the lesson for each step while it works."),
    tp_card(title = "What should I do?",
            radioButtons("run_mode", NULL, width = "100%",
                         choices = c("Quality check only - trim and join, no BLAST (about a minute)" = "qc",
                                     "Test run - the first few samples, with BLAST (a few minutes)" = "test",
                                     "Full run - all samples, with BLAST" = "full"),
                         selected = "qc"),
            conditionalPanel("input.run_mode == 'test'",
                             numericInput("test_n", "How many samples in the test run?", value = 5, min = 1, max = 50, step = 1, width = "260px")),
            uiOutput("run_plan"),
            div(class = "tp-actions",
                uiOutput("run_buttons", inline = TRUE),
                uiOutput("run_buttons_note", inline = TRUE))),
    uiOutput("run_progress"),
    conditionalPanel("output.run_has_log",
      tp_card(tags$details(class = "tp-more",
                           tags$summary("Show what the pipeline prints"),
                           verbatimTextOutput("run_log")))),
    uiOutput("run_lesson"),
    div(class = "tp-actions end",
        tp_goto("settings", "Back", "tp-btn-ghost"),
        tp_goto("results", tagList("Results", tp_arrow()), "tp-btn-ghost"))
  )
}

tp_page_results <- function() {
  div(class = "tp-page",
    tp_head("Step 4", "Results", "The names are careful on purpose: a genus-level result is a finding, not a failure."),
    uiOutput("results_top"),
    uiOutput("results_body"),
    tp_card(title = "Open earlier results",
            sub = "Give the results folder of an earlier run (made by TaxaPeak or by Sanger_Pipeline.R).",
            div(class = "tp-row",
                div(class = "tp-grow", textInput("old_results_dir", NULL, value = "", width = "100%", placeholder = "Results folder of an earlier run")),
                if (tp_can_browse()) actionButton("browse_old", "Browse ...", class = "tp-btn-ghost"),
                actionButton("load_old", "Open", class = "tp-btn-ghost")),
            uiOutput("old_results_message"))
  )
}

tp_page_tree <- function() {
  div(class = "tp-page",
    tp_head("Step 5", "Tree",
            "See how your samples are related to each other and to the type strains they matched. TaxaPeak lines the sequences up, builds a tree, and draws it as a phylogram or a cladogram."),
    uiOutput("tree_setup"),
    uiOutput("tree_result"),
    uiOutput("tree_lessons"),
    div(class = "tp-actions end", tp_goto("results", "Back to the results", "tp-btn-ghost")))
}

tp_page_learn <- function() {
  div(class = "tp-page",
    tp_head(NULL, "Learn", "Every lesson of the pipeline in one place, with the quick quizzes. The numbers in the text follow your settings."),
    uiOutput("learn_score"),
    uiOutput("learn_body"))
}

# ---- the whole page ----------------------------------------------------------------------
tp_theme <- function() {
  tryCatch(bslib::bs_theme(version = 5, preset = "bootstrap"),
           error = function(e) bslib::bs_theme(version = 5))
}

tp_ui <- function(E) {
  S <- E$SETTINGS
  fluidPage(
    theme = tp_theme(),
    title = "TaxaPeak",
    tags$head(
      tags$meta(`http-equiv` = "Content-Security-Policy", content = TP_CSP),
      tags$meta(name = "referrer", content = "no-referrer"),
      tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
      tp_icon_link(),
      tags$link(rel = "stylesheet", href = "taxapeak.css"),
      tags$script(src = "taxapeak.js")),
    div(class = "tp-shell",
        tags$aside(class = "tp-side",
                   div(class = "tp-brand", tags$img(src = "logo-small.svg", alt = "TaxaPeak logo"),
                       div(div(class = "tp-brand-name", HTML("Taxa<span>Peak</span>")),
                           div(class = "tp-brand-tag", "peaks in, names out"))),
                   tp_nav(),
                   div(class = "tp-side-foot",
                       sprintf("TaxaPeak %s", TP_VERSION), tags$br(),
                       "Pipeline v2.2 inside", tags$br(),
                       HTML("&copy; 2026 the authors, CSIR and AcSIR, India."), tags$br(),
                       "Licence CC BY-NC-ND 4.0.", tags$br(),
                       "By Rishi Rajendra Gandhi", tags$br(),
                       "and Dr. Rakhee Khandeparker", tags$br(),
                       "Works offline. The names of the BLAST hits are looked up at NCBI.")),
        tags$main(class = "tp-main",
                  tabsetPanel(id = "page", type = "hidden",
                              tabPanelBody("start", tp_page_start()),
                              tabPanelBody("files", tp_page_files(S)),
                              tabPanelBody("settings", tp_page_settings(S)),
                              tabPanelBody("run", tp_page_run()),
                              tabPanelBody("results", tp_page_results()),
                              tabPanelBody("tree", tp_page_tree()),
                              tabPanelBody("learn", tp_page_learn()))))
  )
}

# The tab icon: the Windows icon file, which holds the logo drawn for each pixel size
tp_icon_link <- function() tags$link(rel = "icon", type = "image/x-icon", href = "taxapeak.ico")

# Shown instead of the app when a page is asked for in a way the guards do not allow
tp_ui_locked <- function() {
  fluidPage(
    theme = tp_theme(), title = "TaxaPeak",
    tags$head(tp_icon_link(), tags$link(rel = "stylesheet", href = "taxapeak.css")),
    div(class = "tp-main", div(class = "tp-page", style = "max-width: 720px; margin-top: 40px;",
        div(class = "tp-hero", tags$img(src = "logo.svg", alt = ""),
            div(h1(HTML("Taxa<span>Peak</span>")), div(class = "tp-lead", "This page is locked"))),
        tp_card(title = "How to open TaxaPeak",
                p("TaxaPeak only answers to the browser window that it opened itself on this computer."),
                p("Close this tab and start TaxaPeak with the ", tags$b("Desktop shortcut"), " (or Start_TaxaPeak.bat). If TaxaPeak is already running, the shortcut opens the right page again.")))))
}

# Shown instead of the app when R packages are missing
tp_ui_missing <- function(missing) {
  fluidPage(
    theme = tp_theme(), title = "TaxaPeak",
    tags$head(tp_icon_link(), tags$link(rel = "stylesheet", href = "taxapeak.css")),
    div(class = "tp-main", div(class = "tp-page", style = "max-width: 720px; margin-top: 40px;",
        div(class = "tp-hero", tags$img(src = "logo.svg", alt = ""),
            div(h1(HTML("Taxa<span>Peak</span>")), div(class = "tp-lead", "is not completely installed yet"))),
        tp_card(title = "What to do",
                p("These R packages are missing:"),
                tags$ul(lapply(missing, tags$li)),
                p("Close this window and double-click ", tags$b("Setup_TaxaPeak.bat"),
                  " in the TaxaPeak folder. It downloads the missing packages (the internet is needed once).")))))
}
