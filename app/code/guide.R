# =============================================================================
#  TaxaPeak - the numbers a student may change, with the safe range and the
#  stop point for each one. The text follows PLAY_AROUND.md of the pipeline.
#
#  min / max  = the ends of the slider (wider than the safe range on purpose:
#               students learn most by seeing what goes wrong outside it)
#  safe       = the range that is safe to play in
#  sweep      = the values tried by "Show me the whole range"
# =============================================================================

TP_GUIDE <- list(
  trim_qv = list(
    label = "Trimming quality (Phred Q)", min = 10, max = 30, step = 1, safe = c(15, 25),
    sweep = c(10, 15, 20, 25, 30), group = "qc",
    what = "The average quality a window of bases must reach for that part of the read to be kept.",
    stop = "Stop below Q15 or above Q25.",
    why  = "Below Q15 the hidden errors rise fast. Above Q25 Sanger reads rarely stay that good, so samples are lost."),
  trim_window = list(
    label = "Trimming window (bases)", min = 5, max = 50, step = 5, safe = c(10, 30),
    sweep = c(5, 10, 20, 30, 50), group = "qc",
    what = "How many bases are averaged when the read is trimmed.",
    stop = "Stop below 10 or above 30.",
    why  = "A very small window reacts to single good bases inside a bad region. A very large one averages bad stretches together with good ones."),
  min_length = list(
    label = "Minimum sequence length (bp)", min = 300, max = 1200, step = 50, safe = c(500, 800),
    sweep = c(400, 500, 600, 700, 800, 900, 1000), group = "qc", engine = "min_single_read",
    what = "The shortest sequence that is still sent to BLAST. It sets both length rules of the pipeline (single read and final sequence).",
    stop = "Never go below 500 bp.",
    why  = "500-525 bp is the published minimum for 16S identification (Janda & Abbott 2007). Shorter sequences cover too few variable regions to separate close relatives."),
  min_overlap = list(
    label = "Minimum F/R overlap (bases)", min = 10, max = 150, step = 10, safe = c(20, 100),
    sweep = c(10, 20, 40, 100, 150), group = "qc",
    what = "How many bases the forward and reverse read must share before they are merged.",
    stop = "Stop below 20 or above about 100.",
    why  = "Below 20, random sequences can match by chance. Above about 100, real overlaps get rejected."),
  min_overlap_identity = list(
    label = "Agreement in the overlap (%)", min = 80, max = 100, step = 1, safe = c(85, 95),
    sweep = c(80, 85, 90, 95, 99), group = "qc",
    what = "How well the forward and reverse read must agree where they overlap.",
    stop = "Stop below 85 %.",
    why  = "Lower values risk joining reads from two different samples. Real overlaps agree at about 95-100 %."),
  max_ambiguous_pct = list(
    label = "Ambiguous bases allowed (%)", min = 0.5, max = 5, step = 0.5, safe = c(1, 3),
    sweep = c(1, 2, 3, 5), group = "qc",
    what = "How many N / IUPAC letters (double peaks) a sequence may contain.",
    stop = "Stop above 3 %.",
    why  = "Many double peaks suggest a mixed culture, and such a sequence can never reach a species name anyway."),
  min_query_cover = list(
    label = "Query cover needed (%)", min = 70, max = 100, step = 1, safe = c(80, 98), group = "blast",
    what = "How much of your sequence must be covered by the BLAST alignment.",
    stop = "Stop below 80 %.",
    why  = "Below 80 % the identity describes only part of your sequence - sometimes a sign of a chimera."),
  blast_max_hits = list(
    label = "BLAST hits kept per sample", min = 5, max = 50, step = 5, safe = c(10, 50), group = "blast",
    what = "How many database matches are kept for each sample.",
    stop = "Stop below 10.",
    why  = "With fewer hits you may not see the competing species that makes a name uncertain."),
  id_species = list(
    label = "Species needs identity of at least (%)", min = 98, max = 100, step = 0.1, safe = c(98.7, 99.5), group = "name",
    what = "The identity a hit must reach before a species name is given.",
    stop = "Never go below 98.7 %.",
    why  = "Different species are often 98.7 % similar (Kim et al. 2014; Yarza et al. 2014), so below that a species name is a guess."),
  id_genus = list(
    label = "Genus needs identity of at least (%)", min = 93, max = 98, step = 0.5, safe = c(94.5, 97), group = "name",
    what = "The identity a hit must reach before a genus name is given.",
    stop = "Stop below 94.5 %.",
    why  = "Below 94.5 % different genera start to overlap (Yarza et al. 2014)."),
  tie_margin = list(
    label = "Lead over the next species (% identity)", min = 0, max = 1.5, step = 0.1, safe = c(0.5, 1.0), group = "name",
    what = "How far the best species must be ahead of every other species before it is named.",
    stop = "Never go below 0.5 %.",
    why  = "Species within 0.5 % of each other cannot be told apart by 16S (Janda & Abbott 2007). A smaller lead creates species names that 16S cannot support.")
)

# name of the matching setting in the pipeline (min_length drives two of them)
tp_engine_name <- function(id) TP_GUIDE[[id]]$engine %||% id

# Is a value inside the safe range?
tp_is_safe <- function(id, value) {
  g <- TP_GUIDE[[id]]
  !is.null(value) && is.finite(value) && value >= g$safe[1] - 1e-9 && value <= g$safe[2] + 1e-9
}

# Values of the app's sliders -> the pipeline's SETTINGS list
tp_apply_sliders <- function(S, values) {
  for (id in names(values)) {
    v <- values[[id]]
    if (is.null(v) || !length(v) || is.na(v)) next
    if (id == "min_length") {
      S$min_single_read <- v
      S$min_consensus_for_blast <- v
    } else {
      S[[id]] <- v
    }
  }
  # PLAY_AROUND.md: keep prefer_clean_pct equal to 100 - id_species
  S$prefer_clean_pct <- round(100 - S$id_species, 2)
  S
}

# The slider value that matches a SETTINGS list
tp_slider_value <- function(S, id) {
  if (id == "min_length") S$min_single_read else S[[id]]
}
