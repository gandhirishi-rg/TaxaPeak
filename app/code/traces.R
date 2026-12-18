# =============================================================================
#  TaxaPeak - the traces on "Your numbers" (step 2).
#
#  For one sample at a time the page draws the chromatogram of each read: the four
#  dye signals, the base calls with their quality, and where the trimming numbers
#  cut the read - yours and the recommended ones - so the numbers can be judged on
#  the peaks themselves. The drawing is done in the browser (www/taxapeak.js).
#  This file reads the .ab1 files and works out the cuts and the joining with the
#  pipeline's own read_ab1(), quality_trim() and build_consensus(), so the page
#  shows exactly what a run would do with these numbers.
# =============================================================================

TP_TRACE_MAX_POINTS <- 8000L

# The samples whose traces can be looked at: a named vector label -> sample key, in the
# order of the table on the Files page
tp_trace_samples <- function(files) {
  if (is.null(files)) return(NULL)
  u <- files[files$Status == "Used", , drop = FALSE]
  if (!nrow(u)) return(NULL)
  keys <- unique(u$Pair_Key)
  first <- match(keys, u$Pair_Key)
  dirs <- vapply(keys, function(k) paste(sort(unique(u$Direction[u$Pair_Key == k])), collapse = ""), "")
  where <- if (length(unique(u$Folder)) > 1) paste0("   (", u$Folder[first], ")") else ""
  only <- ifelse(dirs == "FR", "", ifelse(dirs == "F", "   - forward read only", "   - reverse read only"))
  lab <- paste0(u$Sample_ID[first], where, only)
  lab <- make.unique(lab, sep = " #")
  stats::setNames(keys, lab)
}

# A long folder path shortened for a list: "Group/.../Inj1 2025-11-03"
tp_trace_short_folder <- function(x, max = 50L) {
  vapply(x, function(s) {
    if (nchar(s) <= max) return(s)
    p <- strsplit(s, "/", fixed = TRUE)[[1]]
    if (length(p) > 2) s <- paste(p[1], "...", p[length(p)], sep = "/")
    if (nchar(s) > max + 12) s <- paste0(substr(s, 1, 24), "...", substr(s, nchar(s) - 23, nchar(s)))
    s
  }, "", USE.NAMES = FALSE)
}

# The four dye signals and the peak position of every base of one read, for drawing.
# The signals are cut to the stretch with base calls and thinned to at most
# `max_points` values each, keeping the highest value of every stretch so that no peak
# is lost. NULL if the file holds no trace.
tp_trace_read <- function(path, max_points = TP_TRACE_MAX_POINTS) {
  ab <- tryCatch(suppressWarnings(sangerseqR::read.abif(path)), error = function(e) NULL)
  if (is.null(ab)) return(NULL)
  d <- ab@data
  ploc <- d[["PLOC.2"]] %||% d[["PLOC.1"]]
  chans <- lapply(9:12, function(k) d[[paste0("DATA.", k)]])
  if (is.null(ploc) || !length(ploc) || any(vapply(chans, function(x) is.null(x) || !is.numeric(x) || !length(x), TRUE)))
    return(NULL)
  # which dye is which base: the FWO_ tag, e.g. "GATC" = DATA.9 is G, DATA.10 is A, ...
  ord <- d[["FWO_.1"]] %||% d[["FWO.1"]]
  if (is.raw(ord)) ord <- rawToChar(ord)
  ord <- if (is.character(ord) && length(ord) == 1) strsplit(toupper(substr(ord, 1, 4)), "")[[1]] else character(0)
  if (length(ord) != 4 || !setequal(ord, c("A", "C", "G", "T"))) ord <- c("G", "A", "T", "C")   # ABI's usual order
  len <- min(lengths(chans))
  ploc <- pmin(pmax(as.integer(ploc) + 1L, 1L), len)      # PLOC counts from 0, R from 1 (as sangerseqR does)
  x0 <- max(1L, min(ploc) - 60L)
  x1 <- min(len, max(ploc) + 60L)
  step <- max(1L, as.integer(ceiling((x1 - x0 + 1) / max_points)))
  thin <- function(v) {
    v <- as.numeric(v[x0:x1])
    v[is.na(v) | v < 0] <- 0
    if (step > 1L) {
      pad <- (-length(v)) %% step
      m <- matrix(c(v, numeric(pad)), nrow = step)
      v <- do.call(pmax, lapply(seq_len(step), function(o) m[o, ]))
    }
    as.integer(pmin(v, 1e9))
  }
  tr <- stats::setNames(lapply(chans, thin), ord)
  list(x0 = x0, step = step, ploc = ploc, A = tr$A, C = tr$C, G = tr$G, T = tr$T)
}

# The reads of one sample (forward first), each with the pipeline's reading of the
# file (kept in `cache`, like "Try your numbers") and its trace
tp_trace_load <- function(E, files, key, cache) {
  u <- files[files$Status == "Used" & files$Pair_Key == key, , drop = FALSE]
  u <- u[order(u$Direction != "F", u$Rel_Path), , drop = FALSE]
  lapply(seq_len(nrow(u)), function(i) {
    p <- u$Full_Path[i]
    raw <- if (exists(p, envir = cache, inherits = FALSE)) get(p, envir = cache, inherits = FALSE) else {
      r <- tryCatch(E$read_ab1(p), error = function(e) list(seq = "", qv = integer(0), ok = FALSE, error = conditionMessage(e)))
      assign(p, r, envir = cache)
      r
    }
    list(i = i, dir = u$Direction[i], file = u$File[i], path = p, raw = raw,
         trace = if (isTRUE(raw$ok)) tp_trace_read(p) else NULL)
  })
}

# What the page needs to draw the reads of one sample. Vectors are wrapped in I() so
# that a vector of one value still arrives as a list.
tp_trace_payload <- function(key, label, reads) {
  list(key = key, label = label, reads = lapply(reads, function(r) {
    out <- list(i = r$i, dir = r$dir, file = r$file)
    if (!isTRUE(r$raw$ok)) {
      out$error <- if (nzchar(r$raw$error %||% "")) r$raw$error else "the file could not be read"
      return(out)
    }
    out$n <- nchar(r$raw$seq)
    out$bases <- r$raw$seq
    out$qv <- I(as.integer(r$raw$qv))
    if (is.null(r$trace)) {
      out$error <- "the file holds base calls but no trace to draw"
      return(out)
    }
    m <- min(out$n, length(r$trace$ploc))
    out$ploc <- I(r$trace$ploc[seq_len(m)])
    out$x0 <- r$trace$x0
    out$step <- r$trace$step
    for (b in c("A", "C", "G", "T")) out[[b]] <- I(r$trace[[b]])
    out
  }))
}

# Where one set of numbers cuts a read: the pipeline's quality_trim()
tp_trace_cut <- function(E, raw, S) {
  none <- list(start = NULL, end = NULL, length = 0L)
  if (!isTRUE(raw$ok)) return(none)
  t <- E$quality_trim(raw$seq, raw$qv, S$trim_window, S$trim_qv)
  if (!t$length) return(none)
  list(start = as.integer(t$start), end = as.integer(t$end), length = as.integer(t$length))
}

# The cuts of every read with your numbers and with the recommended ones. If a sample
# has two reads of one direction (a second injection), a run uses the one that keeps
# more bases - `used` says which.
tp_trace_cuts <- function(E, key, reads, yours, rec) {
  cy <- lapply(reads, function(r) tp_trace_cut(E, r$raw, yours))
  cr <- lapply(reads, function(r) tp_trace_cut(E, r$raw, rec))
  len <- vapply(cy, function(x) as.numeric(x$length), 0)
  dirs <- vapply(reads, function(r) r$dir, "")
  list(key = key,
       yours = list(qv = yours$trim_qv, win = yours$trim_window),
       rec = list(qv = rec$trim_qv, win = rec$trim_window),
       reads = lapply(seq_along(reads), function(i) {
         j <- which(dirs == dirs[i])
         list(i = reads[[i]]$i, yours = cy[[i]], rec = cr[[i]], used = j[which.max(len[j])] == i, others = length(j) - 1L)
       }))
}

# Forward and reverse trimmed and joined with one set of numbers: the pipeline's
# quality_trim() and build_consensus(), with the better read of each direction
tp_trace_join <- function(E, reads, S) {
  empty <- list(seq = "", qv = integer(0), start = NA, end = NA, length = 0L)
  trims <- lapply(reads, function(r) if (isTRUE(r$raw$ok)) E$quality_trim(r$raw$seq, r$raw$qv, S$trim_window, S$trim_qv) else empty)
  dirs <- vapply(reads, function(r) r$dir, "")
  best <- function(d) {
    j <- which(dirs == d)
    if (!length(j)) return(NULL)
    list(trim = trims[[j[which.max(vapply(trims[j], function(t) as.numeric(t$length), 0))]]])
  }
  f <- best("F"); r <- best("R")
  cons <- tryCatch(tp_quiet(E$build_consensus(f, r, S)), error = function(e) NULL)
  list(f = f$trim, r = r$trim, cons = cons)
}

# The joining with your numbers next to the recommended ones, for the sample shown
tp_trace_join_box <- function(E, reads, yours, rec) {
  if (!length(reads)) return(NULL)
  a <- tp_trace_join(E, reads, yours)
  b <- tp_trace_join(E, reads, rec)
  num <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
  pct <- function(x) format(round(x, 1), nsmall = 1)
  kept <- function(t) {
    if (is.null(t)) return(span(class = "tp-muted", "no read"))
    if (!isTRUE(t$length > 0)) return(span(class = "tp-check bad", "nothing - the whole read is cut away"))
    tagList(tags$b(num(t$length)), " bases ", span(class = "tp-muted", sprintf("(%d-%d)", t$start, t$end)))
  }
  joined <- function(x) {
    cons <- x$cons
    if (is.null(cons)) return("-")
    if (is.null(x$f) || is.null(x$r)) return("one read only")
    ov <- cons$Overlap_bp %||% NA
    note <- cons$Note %||% ""
    if (identical(cons$Method, "Consensus F+R"))
      return(sprintf("joined: %s bases overlap, %s %% the same", num(ov), pct(cons$Overlap_Identity)))
    if (grepl("cleaner single read", note))
      return(tagList("joined, but one read alone is cleaner and is used",
                     span(class = "tp-muted", sprintf(" (joined: %s %% ambiguous)", sub("^.*had ([0-9.]+)% ambiguous.*$", "\\1", note)))))
    if (!is.na(ov))
      return(tagList("not joined", span(class = "tp-muted", sprintf(" - best overlap %s bases, %s %% the same", num(ov), pct(cons$Overlap_Identity)))))
    "not joined - a read is too short after trimming"
  }
  final <- function(cons) {
    if (is.null(cons)) return("-")
    what <- if (isTRUE(cons$Length > 0))
      sprintf("%s bases, %s %% ambiguous", num(cons$Length), pct(cons$Pct_Ambiguous %||% 0)) else "no sequence"
    used <- if (identical(cons$Method, "Consensus F+R")) " (forward + reverse)" else if (grepl("\\(F\\)", cons$Method)) " (forward read alone)" else
      if (grepl("\\(R", cons$Method)) " (reverse read alone)" else ""
    why <- cons$Reason %||% ""
    why <- if (nzchar(why)) paste0(tolower(substr(why, 1, 1)), substr(why, 2, nchar(why))) else "too short or too unclear"
    tagList(paste0(what, if (isTRUE(cons$Length > 0)) used else ""), tags$br(),
            if (isTRUE(cons$Pass)) span(class = "tp-check ok", HTML("&#10003; goes on to BLAST")) else
              span(class = "tp-check bad", paste("does not pass:", why)))
  }
  outcome <- function(x) list(x$f[c("start", "end", "length")], x$r[c("start", "end", "length")],
                              x$cons[c("Method", "Overlap_bp", "Length", "Pct_Ambiguous", "Pass")])
  same <- identical(outcome(a), outcome(b))
  row <- function(label, x, cls = NULL) tags$tr(class = cls, tags$th(scope = "row", label), tags$td(kept(x$f)), tags$td(kept(x$r)),
                                               tags$td(joined(x)), tags$td(final(x$cons)))
  div(class = "tp-trace-join",
      div(class = "tp-scroll-x",
          tags$table(class = "tp-table",
                     tags$thead(tags$tr(tags$th(""), tags$th("Forward read keeps"), tags$th("Reverse read keeps"),
                                        tags$th("Forward + reverse"), tags$th("The sequence for BLAST"))),
                     tags$tbody(row(if (same) "Your numbers (and the recommended ones)" else "Your numbers", a, "yours"),
                                if (!same) row("The recommended numbers", b)))),
      if (same) div(class = "tp-help", "For this sample your numbers give the same result as the recommended ones."))
}
