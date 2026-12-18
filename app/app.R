# =============================================================================
#  TaxaPeak  -  from chromatogram peaks to the name of your bacterium
#  A point-and-click front end for Sanger_Pipeline.R (v2.2).
#  Copyright (c) 2026 Rishi Rajendra Gandhi, Dr. Rakhee Khandeparker, Council of Scientific and
#  Industrial Research (CSIR), India, and Academy of Scientific and Innovative Research (AcSIR), India.
#  Authors: Rishi Rajendra Gandhi and Dr. Rakhee Khandeparker, CSIR-National Institute of Oceanography, Goa.
#  Licensed under CC BY-NC-ND 4.0: free to use and share; no commercial use, no changed versions (LICENSE.txt).
#
#  Start it with the Desktop shortcut or Start_TaxaPeak.bat. From R:
#      shiny::runApp("app")
#
#  Where things are:
#    engine/Sanger_Pipeline.R   the pipeline itself (unchanged)
#    engine/run_pipeline.R      runs it in a second R process
#    engine/read_choice.R       your own choice of forward and reverse reads (app and runner)
#    code/engine.R              calls the pipeline's functions from the app
#    code/run.R                 starts and follows a run
#    code/security.R            the guards: who may connect, what may be opened or written
#    code/guide.R               the numbers a student may change, with stop points
#    code/views.R               tables, tiles and charts
#    code/tree.R                alignment, trees and their charts (Tree page)
#    code/ui.R, code/server.R   the pages and what the buttons do
#    www/                       look (CSS), logo, a little JavaScript
# =============================================================================

source(file.path("code", "engine.R"), local = TRUE)
source(file.path("code", "security.R"), local = TRUE)
TP_MISSING <- tp_missing_packages()

if (length(TP_MISSING)) {
  # not fully installed: say so in the browser instead of failing in a console
  library(shiny)
  source(file.path("code", "ui.R"), local = TRUE)
  shinyApp(tp_ui_missing(TP_MISSING), function(input, output, session) NULL)
} else {
  TP <- new.env()
  TP$app_dir <- normalizePath(getwd(), winslash = "/")
  TP$E <- tp_load_engine(TP$app_dir)   # attaches Biostrings, sangerseqR, ggplot2 ...
  if ("package:shiny" %in% search()) detach("package:shiny")
  library(shiny)                       # ... and Shiny last, so that its names win
  for (f in c("guide.R", "run.R", "pairs.R", "blastlocal.R", "traces.R", "views.R", "tree.R", "ui.R", "server.R")) source(file.path("code", f), local = TRUE)
  TP$cache <- new.env()                # reads already loaded for "Try your numbers"
  TP$sessions <- 0
  TP$run <- NULL
  TP$integrity <- tryCatch(tp_integrity(dirname(TP$app_dir)), error = function(e) list(ok = NA, n = 0))
  TP$page <- tp_ui(TP$E)
  # the page is handed out only to this computer, and only with the secret of this start (security.R)
  shinyApp(function(req) if (tp_request_allowed(req)) TP$page else tp_ui_locked(), tp_server)
}
