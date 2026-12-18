# =============================================================================
#  TaxaPeak launcher. Started by Start_TaxaPeak.bat (and the Desktop shortcut).
#  Uses the packages in TaxaPeak/library, opens the browser, and stops when the
#  last browser tab has been closed.
#
#  Safety: the app listens only on this computer (127.0.0.1) and answers only
#  to pages that carry a random secret made new at every start. The secret is
#  part of the address that this launcher opens in your browser.
# =============================================================================
local({
  a <- commandArgs(FALSE)
  f <- gsub("~+~", " ", sub("^--file=", "", a[grep("^--file=", a)]), fixed = TRUE)
  here <- if (length(f)) dirname(normalizePath(f)) else getwd()
  root <- normalizePath(file.path(here, ".."), winslash = "/")

  # the app's own package library (made by Setup_TaxaPeak.bat)
  lib <- file.path(root, "library", paste0(R.version$major, ".", sub("\\..*$", "", R.version$minor)))
  if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))

  # Windows: give TaxaPeak's own Desktop and Start-menu shortcuts the current logo, in the
  # background (setup/shortcut.ps1 -Repair: only shortcuts that start this folder, only their icon)
  if (.Platform$OS.type == "windows" && !nzchar(Sys.getenv("TAXAPEAK_NO_SHORTCUT"))) {
    ps1 <- file.path(root, "setup", "shortcut.ps1")
    if (file.exists(ps1)) try(system2("powershell.exe", c("-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-WindowStyle", "Hidden",
                                                         "-File", shQuote(normalizePath(ps1, winslash = "\\")), "-Repair"),
                                      wait = FALSE, stdout = FALSE, stderr = FALSE, invisible = TRUE), silent = TRUE)
  }

  if (!requireNamespace("shiny", quietly = TRUE))
    stop("The R package 'shiny' is missing. Run Setup_TaxaPeak.bat (it needs the internet once).", call. = FALSE)

  # The address of a running TaxaPeak (with its secret) is kept in your own user profile,
  # not in the TaxaPeak folder, so other users of this computer cannot read it.
  cfg <- Sys.getenv("TAXAPEAK_CONFIG_DIR", "")
  if (!nzchar(cfg)) cfg <- tools::R_user_dir("TaxaPeak", "config")
  dir.create(cfg, showWarnings = FALSE, recursive = TRUE)
  url_file <- file.path(cfg, "running.txt")

  # Already running? Then only open the browser again.
  if (file.exists(url_file)) {
    u <- tryCatch(readLines(url_file, warn = FALSE)[1], error = function(e) "")
    local_address <- grepl("^http://127\\.0\\.0\\.1:[0-9]{1,5}/\\?token=[A-Za-z0-9]+$", u)
    alive <- local_address && tryCatch({
      old <- options(timeout = 3); on.exit(options(old), add = TRUE)
      con <- url(u, open = "rb"); close(con); TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (isTRUE(alive)) {
      cat("  TaxaPeak is already running. Opening it in your browser.\n")
      try(utils::browseURL(u), silent = TRUE)
      return(invisible())
    }
    unlink(url_file)
  }

  port <- suppressWarnings(as.integer(Sys.getenv("TAXAPEAK_PORT", "")))
  if (is.na(port)) port <- httpuv::randomPort()

  # a new random secret for this start (from the operating system's random source)
  token <- tryCatch(paste(as.character(openssl::rand_bytes(24)), collapse = ""), error = function(e) "")
  if (!grepl("^[0-9a-f]{48}$", token)) {
    stop("A random secret could not be made (the R package 'openssl' is missing). Run Setup_TaxaPeak.bat again.", call. = FALSE)
  }
  u <- sprintf("http://127.0.0.1:%d/?token=%s", port, token)
  try(writeLines(u, url_file), silent = TRUE)
  on.exit(unlink(url_file), add = TRUE)

  options(taxapeak.autostop = TRUE, taxapeak.token = token)
  cat("\n  TaxaPeak is running on this computer only (port ", port, ").\n",
      "  If the browser did not open, start TaxaPeak again from the Desktop shortcut.\n",
      "  TaxaPeak stops when you close its browser tab (after a run has finished)\n",
      "  or when you close this window.\n\n", sep = "")
  open_it <- if (nzchar(Sys.getenv("TAXAPEAK_NO_BROWSER"))) FALSE else function(url) utils::browseURL(u)
  shiny::runApp(file.path(root, "app"), port = port, host = "127.0.0.1", launch.browser = open_it, quiet = TRUE)
})
