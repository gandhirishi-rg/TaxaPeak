# =============================================================================
#  TaxaPeak - your own choice of forward and reverse reads.
#
#  Used by the app (Your files page, "Try your numbers") and by run_pipeline.R.
#
#  Sanger_Pipeline.R is not changed. For a run with your choice, the runner
#  hands the script only the reads you chose, each renamed in memory to
#      <sample>__F__<file name>   or   <sample>__R__<file name>
#  plus one file-name pattern that reads exactly that. Nothing is renamed,
#  copied or moved on disk; the script then trims, joins and BLASTs as always.
#  Negative controls and skipped duplicate copies stay as the script finds them.
#
#  A choice is a list with one entry per sample (named by its pair key):
#      list(F = "auto" | "none" | <Rel_Path of a read>, R = ..., use = TRUE/FALSE)
#  A sample without an entry is "auto", "auto", used.
#
#  Pairs you make yourself (ticked on the Files page) are extra samples, kept in
#  `own`: a list of list(Key = "own||<n>", Sample_ID = <your name>, Group, Run, Folder).
#  Their reads are named in `choice` like any other choice.
# =============================================================================

TP_CHOICE_RX <- "^(?<id>.+?)__(?<dir>[FR])__"
TP_CHOICE_PATTERN_NAME <- "chosen in TaxaPeak"
TP_CHOICE_MAX_OPTIONS <- 40          # reads offered per sample in a big flat folder
TP_CHOICE_FREE <- c("Used", "Skipped: name not recognised")   # reads that may be chosen

# One row per sample, in the order the pipeline pairs them
tp_choice_rows <- function(files, own = NULL) {
  used <- files[files$Status == "Used", , drop = FALSE]
  keys <- unique(used$Pair_Key)
  first <- match(keys, used$Pair_Key)
  out <- data.frame(Key = keys, Sample_ID = used$Sample_ID[first], Group = used$Group[first],
                    Run = used$Run[first], Folder = used$Folder[first], stringsAsFactors = FALSE)
  if (length(own)) out <- rbind(out, do.call(rbind, lapply(own, function(o)
    data.frame(Key = o$Key, Sample_ID = o$Sample_ID, Group = o$Group, Run = o$Run, Folder = o$Folder, stringsAsFactors = FALSE))))
  rownames(out) <- NULL
  out
}
tp_is_own <- function(key) startsWith(key, "own||")

# The reads that may be chosen for one sample (indices into `files`): every read of the
# same run folder that is not a duplicate copy or a negative control. In a big flat
# folder only the reads of the same sample name and the reads whose names were not
# understood are offered. The sample's own reads come first.
tp_choice_candidates <- function(files, row) {
  free <- files$Status %in% TP_CHOICE_FREE
  same_run <- free & files$Group == row$Group & files$Run == row$Run
  idx <- which(same_run)
  if (length(idx) > TP_CHOICE_MAX_OPTIONS)
    idx <- which(same_run & (is.na(files$Sample_ID) | files$Sample_ID == row$Sample_ID))
  own <- files$Pair_Key[idx] %in% row$Key & files$Status[idx] == "Used"
  same_id <- !is.na(files$Sample_ID[idx]) & files$Sample_ID[idx] == row$Sample_ID
  idx <- idx[order(!own, !same_id, files$Rel_Path[idx])]
  utils::head(idx, TP_CHOICE_MAX_OPTIONS)
}

# What a sample's dropdowns offer: its candidates, plus the reads chosen for it now (a pair you
# made may use reads from two run folders)
tp_choice_offer <- function(files, row, entry) {
  now <- match(c(entry$F, entry$R), files$Rel_Path)
  unique(c(now[!is.na(now)], tp_choice_candidates(files, row)))
}

tp_choice_entry <- function(choice, key) {
  e <- choice[[key]]
  list(F = e$F %||% "auto", R = e$R %||% "auto", use = !isFALSE(e$use))
}

# TRUE when nothing was changed: the run is then exactly the plain script's
tp_choice_is_default <- function(choice, own = NULL) {
  if (length(own)) return(FALSE)
  if (!length(choice)) return(TRUE)
  all(vapply(choice, function(e) identical(e$F %||% "auto", "auto") && identical(e$R %||% "auto", "auto") &&
               !isFALSE(e$use), TRUE))
}

# Which read is used for which sample and direction.
# Returns list(assign = data.frame(Key, Sample_ID, Group, Run, Folder, Direction, Rel_Path, How),
#              left_out = keys, empty = keys without any read, problems = character)
tp_choice_resolve <- function(files, choice, own = NULL) {
  rows <- tp_choice_rows(files, own)
  problems <- character(0)
  # reads named explicitly anywhere
  ex <- do.call(rbind, c(list(data.frame(Key = character(0), Direction = character(0), Rel_Path = character(0),
                                         stringsAsFactors = FALSE)),
    lapply(rows$Key, function(k) {
      e <- tp_choice_entry(choice, k)
      if (!e$use) return(NULL)
      d <- c(F = e$F, R = e$R); d <- d[!d %in% c("auto", "none")]
      if (!length(d)) return(NULL)
      data.frame(Key = k, Direction = names(d), Rel_Path = unname(d), stringsAsFactors = FALSE)
    })))
  gone <- !ex$Rel_Path %in% files$Rel_Path[files$Status %in% TP_CHOICE_FREE]
  if (any(gone)) problems <- c(problems, sprintf("%s can no longer be used (it is not in the folder, or it is a duplicate copy or a negative control).",
                                                 unique(ex$Rel_Path[gone])))
  twice <- unique(ex$Rel_Path[duplicated(ex$Rel_Path)])
  for (p in twice) {
    w <- ex[ex$Rel_Path == p, ]
    problems <- c(problems, sprintf("%s is chosen more than once (%s). A read can belong to one sample only.", basename(p),
                                    paste(sprintf("sample %s %s", rows$Sample_ID[match(w$Key, rows$Key)],
                                                  ifelse(w$Direction == "F", "forward", "reverse")), collapse = " and ")))
  }
  out <- list(); left <- character(0); empty <- character(0)
  for (i in seq_len(nrow(rows))) {
    k <- rows$Key[i]; e <- tp_choice_entry(choice, k)
    if (!e$use) { left <- c(left, k); next }
    n_before <- length(out)
    for (d in c("F", "R")) {
      v <- e[[d]]
      if (identical(v, "none")) next
      if (identical(v, "auto")) {
        rel <- files$Rel_Path[files$Status == "Used" & files$Pair_Key == k & files$Direction == d]
        rel <- setdiff(rel, ex$Rel_Path)            # a read you gave to another sample leaves this one
        how <- "automatic"
      } else { rel <- v; how <- "your choice" }
      if (length(rel)) out[[length(out) + 1]] <- data.frame(Key = k, Sample_ID = rows$Sample_ID[i], Group = rows$Group[i],
                                                            Run = rows$Run[i], Folder = rows$Folder[i], Direction = d,
                                                            Rel_Path = rel, How = how, stringsAsFactors = FALSE)
    }
    if (length(out) == n_before) empty <- c(empty, k)
  }
  assign <- if (length(out)) do.call(rbind, out) else
    data.frame(Key = character(0), Sample_ID = character(0), Group = character(0), Run = character(0), Folder = character(0),
               Direction = character(0), Rel_Path = character(0), How = character(0), stringsAsFactors = FALSE)
  if (!nrow(assign)) problems <- c(problems, "With this choice no sample has a read left.")
  list(assign = assign, left_out = left, empty = empty, problems = unique(problems))
}

# The scan table as the pipeline will see it with this choice (tiles, "Try your numbers")
tp_choice_apply <- function(files, res) {
  out <- files
  rows <- tp_choice_rows(files)
  was_used <- out$Status == "Used"
  out$Status[was_used] <- ifelse(out$Pair_Key[was_used] %in% res$left_out, "Left out by you", "Not chosen")
  a <- res$assign
  i <- match(a$Rel_Path, out$Rel_Path)
  ok <- !is.na(i); a <- a[ok, , drop = FALSE]; i <- i[ok]
  out$Sample_ID[i] <- a$Sample_ID; out$Direction[i] <- a$Direction
  out$Pair_Key[i] <- a$Key; out$Group[i] <- a$Group
  out$Status[i] <- "Used"
  out
}

# For run_pipeline.R: the pipeline's own scan, cut down to your choice
tp_choice_for_pipeline <- function(df, assign, S) {
  if (is.null(df)) return(df)
  i <- match(assign$Rel_Path, df$Rel_Path)
  if (anyNA(i)) stop("These chosen reads are no longer in the input folder: ",
                     paste(assign$Rel_Path[is.na(i)], collapse = ", "), call. = FALSE)
  chosen <- df[i, , drop = FALSE]
  chosen$File <- sprintf("%s__%s__%s", assign$Sample_ID, assign$Direction, chosen$File)
  chosen$Folder <- assign$Folder; chosen$Group <- assign$Group; chosen$Run <- assign$Run
  name <- tools::file_path_sans_ext(df$File)
  control <- grepl(S$control_pattern, name, ignore.case = TRUE)
  dupe <- isTRUE(S$remove_duplicates) & !is.na(df$Duplicate_Of)
  rest <- df[(control | dupe) & !df$Rel_Path %in% assign$Rel_Path, , drop = FALSE]
  out <- rbind(chosen, rest)
  out <- out[order(out$Rel_Path), , drop = FALSE]
  rownames(out) <- NULL
  out
}

tp_choice_write <- function(assign, file) jsonlite::write_json(assign, file, auto_unbox = FALSE, pretty = TRUE)
tp_choice_read <- function(file) {
  a <- jsonlite::read_json(file, simplifyVector = TRUE)
  need <- c("Key", "Sample_ID", "Group", "Run", "Folder", "Direction", "Rel_Path")
  if (!is.data.frame(a) || !all(need %in% names(a)) || !nrow(a) || !all(a$Direction %in% c("F", "R")))
    stop("The file with the chosen reads is damaged: ", file, call. = FALSE)
  a[] <- lapply(a, as.character)
  a
}

# The record kept in the results folder: which read went into which sample
tp_choice_record <- function(files, res, own = NULL) {
  rows <- tp_choice_rows(files, own)
  a <- res$assign
  np <- if ("Name_Pattern" %in% names(files)) as.character(files$Name_Pattern[match(a$Rel_Path, files$Rel_Path)]) else rep("", nrow(a))
  np[is.na(np)] <- ""
  out <- data.frame(Sample = a$Sample_ID, Group = a$Group, Run = a$Run,
                    Read = ifelse(a$Direction == "F", "forward", "reverse"), File = a$Rel_Path,
                    Chosen = ifelse(tp_is_own(a$Key), "by you (pair you made)",
                             ifelse(a$How == "your choice", "by you",
                             ifelse(startsWith(np, "read by TaxaPeak"),
                                    "automatically (TaxaPeak's reading of the name)", "automatically (file name)"))), stringsAsFactors = FALSE)
  gone <- rows[rows$Key %in% c(res$left_out, res$empty), , drop = FALSE]
  if (nrow(gone)) out <- rbind(out, data.frame(Sample = gone$Sample_ID, Group = gone$Group, Run = gone$Run, Read = "-", File = "-",
                                               Chosen = ifelse(gone$Key %in% res$left_out, "left out by you", "no read chosen"),
                                               stringsAsFactors = FALSE))
  out
}

# ---- pairs you make yourself ------------------------------------------------------
# Reads that can be ticked: every read that is not a duplicate copy or a negative control
tp_pair_free <- function(files) {
  j <- which(files$Status %in% TP_CHOICE_FREE)
  j[order(files$Folder[j], files$File[j])]
}

# "08" and "8" are the same sample for the pipeline, so a name of digits loses its leading zeros
tp_pair_clean_name <- function(name) {
  n <- trimws(as.character(name %||% "")[1])
  if (is.na(n)) n <- ""
  if (grepl("^[0-9]+$", n)) n <- sub("^0+(?=[0-9])", "", n, perl = TRUE)
  n
}

# A name for a pair you make: "" when it can be used, otherwise the reason
tp_pair_name_problem <- function(name, folder, group, rows, S) {
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$", name) || grepl("__", name, fixed = TRUE))
    return("Give the sample a name of letters and digits (also . _ - , up to 40 characters), for example S12 or 12b.")
  if (grepl(S$control_pattern, name, ignore.case = TRUE))
    return("This name starts like a negative control (NIL, NTC, NEG ...), so the pipeline would treat it as one. Choose another name.")
  here <- if (identical(S$pair_within, "folder")) rows$Folder == folder else rows$Group == group
  if (any(here & tolower(rows$Sample_ID) == tolower(name)))
    return(sprintf("There is already a sample %s in this folder. Give the pair another name, or change the reads of sample %s in the table below.", name, name))
  ""
}

# A name to start with: the sample the reads were read as, else the start of the file name
tp_pair_suggest_name <- function(files, j, rows, S) {
  ids <- unique(stats::na.omit(files$Sample_ID[j]))
  base <- if (length(ids) == 1) ids else {
    stem <- sub("[^A-Za-z0-9].*$", "", tools::file_path_sans_ext(files$File[j[1]]))
    if (nzchar(stem)) substr(stem, 1, 20) else "pair"
  }
  base <- tp_pair_clean_name(base)
  if (!grepl("^[A-Za-z0-9]", base)) base <- paste0("S", base)
  f <- files$Folder[j[1]]; g <- files$Group[j[1]]
  for (cand in c(base, paste0(base, letters[2:26]))) if (!nzchar(tp_pair_name_problem(cand, f, g, rows, S))) return(cand)
  base
}

# Where each read is now: "sample 12 - forward", "not used" (named by Rel_Path).
# `names`: the names to show for the rows (the app adds the folder where two are the same)
tp_choice_where <- function(files, res, rows, names = NULL) {
  a <- res$assign
  out <- stats::setNames(rep("not used", nrow(files)), files$Rel_Path)
  nm <- (names %||% rows$Sample_ID)[match(a$Key, rows$Key)]
  out[a$Rel_Path] <- sprintf("sample %s - %s", nm, ifelse(a$Direction == "F", "forward", "reverse"))
  out
}
