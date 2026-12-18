# =============================================================================
#  TaxaPeak - the guards.
#
#  TaxaPeak runs a small web server on this computer and shows its pages in
#  the browser. These functions decide who may talk to that server, what may
#  be written to disk, what may be opened, and how text from outside (file
#  names, NCBI answers, result folders made by someone else) is treated.
#  Plain functions, so tests/test_app.R can attack them.
# =============================================================================

# ---- 1. Who may talk to the app? ---------------------------------------------------
# Only this computer. The server listens on 127.0.0.1 (see setup/launch.R); on top of
# that every page request and every live connection must
#   (a) be addressed to 127.0.0.1 / localhost   - stops "DNS rebinding", where a web
#       site makes its own name point at your computer;
#   (b) come from a page of the app itself       - stops another web site that is open
#       in your browser from connecting to the app behind your back;
#   (c) carry the secret of this start           - stops other programs and other users
#       of the same computer. The launcher makes a new random secret at every start
#       and opens the browser with it.
TP_LOCAL_NAME <- "(127\\.0\\.0\\.1|localhost|\\[::1\\])(:[0-9]{1,5})?"

tp_host_is_local <- function(host) {
  is.character(host) && length(host) == 1 && !is.na(host) && grepl(paste0("^", TP_LOCAL_NAME, "$"), host)
}
# A live connection opened by a browser page names the page's own address ("Origin").
# It must be exactly the address of this app - not another site, and not another
# program's page on this computer either.
tp_origin_is_own <- function(origin, host) {
  if (is.null(origin) || !length(origin) || !nzchar(origin)) return(TRUE)     # not opened by a browser page
  is.character(origin) && length(origin) == 1 && tp_host_is_local(host) && identical(origin, paste0("http://", host))
}
tp_token <- function() getOption("taxapeak.token", "")
tp_token_ok <- function(query_string) {
  tok <- tp_token()
  if (!nzchar(tok)) return(TRUE)                 # started by hand from R (no launcher): no secret in use
  # [["token"]] and not $token: "$" would also accept a name that merely starts with "token"
  given <- tryCatch(shiny::parseQueryString(query_string %||% "")[["token"]], error = function(e) NULL)
  is.character(given) && length(given) == 1 && identical(given, tok)
}
tp_request_allowed <- function(req) {
  tp_host_is_local(req$HTTP_HOST %||% "") && tp_token_ok(req$QUERY_STRING)
}
tp_session_allowed <- function(session) {
  req <- session$request
  tp_host_is_local(req$HTTP_HOST %||% "") && tp_origin_is_own(req$HTTP_ORIGIN, req$HTTP_HOST %||% "") &&
    tp_token_ok(shiny::isolate(session$clientData$url_search))
}

# The browser may load scripts, styles, pictures and data only from the app itself.
# So even if hostile text ever got onto a page, it could not pull in code from, or send
# data to, another server.
TP_CSP <- paste(
  "default-src 'self'",
  "script-src 'self' 'unsafe-inline' 'unsafe-eval'",
  "style-src 'self' 'unsafe-inline'",
  "img-src 'self' data: blob:",
  "font-src 'self' data:",
  "connect-src 'self' ws://127.0.0.1:* ws://localhost:*",
  "object-src 'none'", "base-uri 'self'", "form-action 'self'", sep = "; ")

# ---- 2. Values that come from the page ------------------------------------------------
# A page can be made to send anything, so numbers are forced into their range and
# choices into their list before they are used.
tp_clamp <- function(x, lo, hi, default) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1 || is.na(x)) return(default)
  min(hi, max(lo, x))
}
tp_pick <- function(x, choices, default) {
  if (is.character(x) && length(x) == 1 && !is.na(x) && x %in% choices) x else default
}

# ---- 3. NCBI e-mail and key --------------------------------------------------------------
# They are written to the personal .Renviron file. Only plain characters are accepted,
# so a crafted value can never add a line of its own to that file.
tp_valid_email <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && nchar(x) <= 254 &&
    grepl("^[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\\.[A-Za-z]{2,}$", x)
}
tp_valid_key <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && grepl("^[A-Za-z0-9]{8,128}$", x)
}
tp_env_value_safe <- function(x) {
  is.character(x) && length(x) == 1 && !is.na(x) && grepl("^[A-Za-z0-9@._%+-]*$", x)
}

# ---- 4. Opening files from a page -----------------------------------------------------------
# "Open" hands a file to Windows. Only documents inside the results folder may be opened -
# never a program or a script, even if someone put one there.
TP_OPEN_EXT <- c("xlsx", "csv", "pdf", "txt", "fasta", "nwk", "json", "png", "tif", "tiff")   # not svg: an SVG file can carry a script
tp_can_open <- function(path, root) {
  if (!is.character(path) || length(path) != 1 || is.na(path) || !nzchar(path)) return(FALSE)
  if (!is.character(root) || length(root) != 1 || is.na(root) || !nzchar(root)) return(FALSE)
  if (!file.exists(path) || !dir.exists(root)) return(FALSE)
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  r <- sub("/+$", "", normalizePath(root, winslash = "/", mustWork = FALSE))
  if (.Platform$OS.type == "windows") { p <- tolower(p); r <- tolower(r) }
  if (identical(sub("/+$", "", p), r)) return(TRUE)           # the results folder itself
  if (!startsWith(p, paste0(r, "/"))) return(FALSE)           # somewhere else
  if (dir.exists(path)) return(FALSE)                         # no other folders
  tolower(tools::file_ext(p)) %in% TP_OPEN_EXT
}

# ---- 5. Text from outside on a page -----------------------------------------------------------
# All such text is escaped before it is shown (views.R). A CSS class built from data
# keeps only letters, digits, "-" and "_".
tp_class_safe <- function(x) gsub("[^A-Za-z0-9_-]", "", ifelse(is.na(x), "", as.character(x)))

# ---- 6. Results read from disk -------------------------------------------------------------------
# R's saved-object files (.rds) could run code when read by R older than 4.4.0
# (CVE-2024-27322). A results folder may come from someone else, so on older R the app
# reads the Excel report instead.
tp_rds_is_safe_here <- function() getRversion() >= "4.4.0"

# Keep only what the app needs, in the shape it expects. Secrets never stay in results.
tp_clean_results <- function(res, E) {
  if (!is.list(res) || !is.data.frame(res$pairs)) return(NULL)
  need <- c("Sample_Key", "Sample_ID", "Group", "Pass", "Sequence")
  if (!all(need %in% names(res$pairs))) return(NULL)
  df <- function(x) if (is.data.frame(x) && nrow(x) > 0) as.data.frame(x, stringsAsFactors = FALSE) else NULL
  S <- E$SETTINGS
  old <- if (is.list(res$settings)) res$settings else list()
  for (k in setdiff(names(S), c("ncbi_api_key", "ncbi_email"))) {
    v <- old[[k]]
    if (is.null(v) || !is.atomic(v) || length(v) < 1 || length(v) > 50) next
    if (is.numeric(S[[k]])) {
      v <- suppressWarnings(as.numeric(v))
      if (length(v) != 1 || is.na(v)) next
    } else if (is.logical(S[[k]])) {
      v <- as.logical(v)[1]
      if (is.na(v)) next
    } else v <- as.character(v)
    S[[k]] <- v
  }
  S <- tryCatch(E$tidy_settings(S), error = function(e) E$SETTINGS)
  S$ncbi_api_key <- ""
  S$ncbi_email <- ""
  # the two notes the app's runner adds (engine/run_pipeline.R): where BLAST ran, and whether
  # names could come from type strains only. Results made before TaxaPeak 0.4.0 were BLASTed at NCBI.
  bw <- old$blast_where
  S$blast_where <- if (is.character(bw) && length(bw) == 1 && grepl("^[A-Za-z0-9 ().+-]{1,60}$", bw)) bw else "NCBI"
  S$type_strains_only <- isTRUE(as.logical(old$type_strains_only)[1]) || identical(S$blast_database, "16S")
  pairs <- as.data.frame(res$pairs, stringsAsFactors = FALSE)
  pairs$Pass <- as.logical(pairs$Pass)
  pairs$Pass[is.na(pairs$Pass)] <- FALSE
  pairs$Sequence <- gsub("[^A-Za-z]", "", ifelse(is.na(pairs$Sequence), "", as.character(pairs$Sequence)))
  list(files = df(res$files), pairs = pairs, identification = df(res$identification), hits = df(res$hits), settings = S)
}

# ---- 7. Test switches -------------------------------------------------------------------------------
# The self-tests send the BLAST traffic to a fake NCBI on this computer through two
# environment variables. They are honoured only for an address on this computer, so they
# cannot be used to send sequences to some other server.
tp_local_test_url <- function(u) {
  is.character(u) && length(u) == 1 && grepl("^http://(127\\.0\\.0\\.1|localhost)(:[0-9]{1,5})?/", u)
}

# ---- 8. Are the program files the delivered ones? ----------------------------------------------------
# CHECKSUMS.sha256 in the TaxaPeak folder lists the SHA-256 of every delivered file.
# Returns list(ok, n, changed, missing, reason).
tp_integrity <- function(root) {
  man <- file.path(root, "CHECKSUMS.sha256")
  if (!file.exists(man)) return(list(ok = NA, n = 0, changed = character(0), missing = character(0), reason = "no checksum list"))
  if (!requireNamespace("openssl", quietly = TRUE)) return(list(ok = NA, n = 0, changed = character(0), missing = character(0), reason = "package openssl is missing"))
  lines <- readLines(man, warn = FALSE)
  lines <- lines[grepl("^[0-9a-f]{64}\\s+\\S", lines)]
  want <- sub("\\s.*$", "", lines)
  rel <- sub("^[0-9a-f]{64}\\s+\\*?", "", lines)
  path <- file.path(root, rel)
  here <- file.exists(path)
  got <- rep(NA_character_, length(path))
  got[here] <- vapply(path[here], function(p) {
    con <- file(p, "rb"); on.exit(close(con))
    paste(as.character(openssl::sha256(con)), collapse = "")
  }, "")
  changed <- rel[here & got != want]
  list(ok = all(here) && !length(changed), n = length(rel), changed = changed, missing = rel[!here], reason = "")
}

# The sizes held by a Windows .ico file (for the setup check of the Desktop icon); integer(0) if it is no icon
tp_ico_sizes <- function(path) {
  if (!file.exists(path)) return(integer(0))
  b <- readBin(path, "raw", n = min(file.size(path), 65536))
  if (length(b) < 6) return(integer(0))
  u16 <- function(i) as.integer(b[i]) + 256L * as.integer(b[i + 1])
  if (u16(1) != 0 || u16(3) != 1) return(integer(0))
  n <- u16(5)
  if (n < 1 || n > 64 || length(b) < 6 + 16 * n) return(integer(0))
  vapply(seq_len(n), function(k) { w <- as.integer(b[7 + 16 * (k - 1)]); if (w == 0L) 256L else w }, 0L)
}
