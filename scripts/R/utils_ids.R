# Shared setup, configuration, filename parsing and canonical recording IDs.
# Every step script sources this file first.

suppressPackageStartupMessages(suppressWarnings({
  library(tidyverse)
  library(data.table)
  library(yaml)
}))

# ---- project root & config ---------------------------------------------------

# ROOT = the folder holding scripts/ and output/. DATA_ROOT = the nearest folder at or above ROOT that holds the raw
# WORMLAB_* folders (they may sit one level up, e.g. when the pipeline lives in its own subfolder of the experiment).
find_up <- function(start, test, what) {
  d <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (test(d)) return(d)
    parent <- dirname(d)
    if (parent == d) stop("Could not find ", what, ". Run scripts from inside the project.")
    d <- parent
  }
}
find_project_root <- function(start = getwd())
  find_up(start, function(d) file.exists(file.path(d, "scripts", "config.yml")), "project root (folder containing scripts/config.yml)")

ROOT <- Sys.getenv("WORMLAB_ROOT", find_project_root())
CFG <- yaml::read_yaml(file.path(ROOT, "scripts", "config.yml"))
DATA_ROOT <- find_up(ROOT, function(d) dir.exists(file.path(d, CFG$paths$data_dir)), paste0("raw data folder ", CFG$paths$data_dir))
RAW_DIRS <- c(unlist(CFG$paths[c("data_dir", "metadata_dir", "project_dir", "video_dir")]), "WORMLAB_SCALE_IMAGES")

proj_path <- function(...) {
  parts <- c(...)
  base <- if (length(parts) && sub("/.*", "", parts[1]) %in% RAW_DIRS) DATA_ROOT else ROOT
  do.call(file.path, as.list(c(base, parts)))
}
# Every script writes only into its own numbered folder: output/<step>/ (same name as the script).
STEPS <- c("1_ingest", "2_track_repair", "3_build_dataset", "4_genotype_compare")
out_path <- function(step, ...) {
  p <- file.path(ROOT, CFG$paths$output_dir, STEPS[step], ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(msg)
  invisible(msg)
}

# Machine-only data passed between steps: output/_cache/<step>/ (not for human review).
cache_path <- function(step, ...) {
  p <- file.path(ROOT, CFG$paths$output_dir, "_cache", STEPS[step], ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

# Write a human-facing table as CSV into output/<step>/. rds = TRUE also keeps a copy in the cache for later steps.
write_table <- function(df, step, ..., rds = FALSE) {
  p <- out_path(step, ...)
  data.table::fwrite(df, p)
  if (rds) saveRDS(df, cache_path(step, sub("\\.csv(\\.gz)?$", ".rds", basename(p))))
  invisible(p)
}
save_cache <- function(obj, step, name) saveRDS(obj, cache_path(step, name))
read_rds_out <- function(step, ...) readRDS(cache_path(step, ...))

# ---- canonical recording IDs -------------------------------------------------

WORD_NUM <- c(ONE = 1, TWO = 2, THREE = 3, FOUR = 4, FIVE = 5, SIX = 6, SEVEN = 7, EIGHT = 8, NINE = 9, TEN = 10,
              ELEVEN = 11, TWELVE = 12)
NUM_RE <- paste0("([0-9]+|", paste(names(WORD_NUM), collapse = "|"), ")")

word_or_int <- function(x) {
  x <- toupper(x)
  out <- suppressWarnings(as.integer(x))
  out[is.na(out)] <- unname(WORD_NUM[x[is.na(out)]])
  out
}

# Parse round / ring from any naming variant:
#   ROUND_FIVE/RING_TWO, ROUND_TWELVE, DAY02_ROUND03__RING02, DAY05_ROUND010_RING01, Day01_Round01_Ring02_Video...,
#   DAY01_ROUND01_RING_01_PROJECT
parse_round_ring <- function(x) {
  u <- toupper(x)
  rnd <- str_match(u, paste0("ROUND[_ ]*0*", NUM_RE))[, 2]
  rng <- str_match(u, paste0("RING[_ ]*0*", NUM_RE))[, 2]
  day <- str_match(u, "DAY[_ ]*0*([0-9]+)")[, 2]
  tibble(day = as.integer(day), round = word_or_int(rnd), ring = word_or_int(rng))
}

day_of_round <- function(round) as.integer(unlist(CFG$design$day_of_round)[as.character(round)])

make_recording_id <- function(round, ring) {
  ifelse(is.na(round) | is.na(ring), NA_character_,
         sprintf("D%d_R%02d_RG%d", day_of_round(round), as.integer(round), as.integer(ring)))
}

canon_id <- function(x) {
  p <- parse_round_ring(x)
  make_recording_id(p$round, p$ring)
}

# ---- export filename parsing --------------------------------------------------

# The metrics exported once per ring are listed in config.yml (files.per_ring_metrics); every ring is checked for all.
PER_RING_METRICS <- unlist(CFG$files$per_ring_metrics)
PER_TRACK_METRICS <- c("Bending Angles - Multiple", "Curvature Map", "Center Points")
ALL_METRICS <- c(PER_RING_METRICS, PER_TRACK_METRICS)
# WormLab writes each ring in two export batches; these metrics form the position/speed batch, all others body/shape.
POSITION_BATCH <- c("Direction", "Mobility", "Moving Average Speed", "Pirouette", "Position Speed Statistics", "Position",
                    "Reversal", "Smoothed Speed", "Speed", "Track Summary", "Center Points")

# Standard name: BatchExport[_<smoothing word>][.csv]_<Metric>[Track_<n>].csv (smoothing word from config, may be empty)
SMOOTHING_WORD <- CFG$files$smoothing_word %||% ""
CANON_PREFIX <- if (nzchar(SMOOTHING_WORD)) paste0("BatchExport_", SMOOTHING_WORD) else "BatchExport"

# Generic, lenient pattern: captures every variant observed so that the validator can report each deviation.
# Groups: 2 = separator before the smoothing word, 3 = smoothing word (both absent when there is no smoothing word).
FILE_RE <- "^(BatchExport)(?:([._]*)(KALMAN[A-Z]*))?(\\.csv)?_(.+?)(?:Track_([0-9]+))?\\.csv$"

# ---- repaired re-exports ------------------------------------------------------
# After the tracks are repaired by hand in WormLab, the data are re-exported with a 'repair' suffix, either in the file
# names (e.g. ..._Area_repair.csv) or in a folder name (e.g. RING_ONE_REPAIR/ or RING_ONE/repair/). The exact form is
# not known until the first re-export, so matching is lenient (any case, 'repair' or 'repaired').
REPAIR_WORD <- CFG$paths$repair_pattern %||% "repair"
is_repair_name <- function(x) grepl(paste0(REPAIR_WORD, "(ed)?"), x, ignore.case = TRUE)
strip_repair <- function(x) {
  w <- paste0("(?i)", REPAIR_WORD, "(ed)?")
  x <- gsub(paste0("[ _.-]*", w, "(?=\\.csv$|$)"), "", x, perl = TRUE)       # suffix: ..._repair.csv / RING_ONE_REPAIR
  x <- gsub(paste0("^", w, "[ _.-]*"), "", x, perl = TRUE)                     # prefix: repair_...
  gsub(paste0("([ _.-])", w, "[ _.-]"), "\\1", x, perl = TRUE)                # infix: ..._repair_...
}
repair_token <- function(x) str_extract(x, regex(paste0("[ _.-]*", REPAIR_WORD, "(ed)?"), ignore_case = TRUE))

parse_export_name <- function(fname) {
  m <- str_match(strip_repair(fname), regex(FILE_RE, ignore_case = FALSE))
  raw_metric <- str_trim(m[, 6])
  # fuzzy match against the controlled vocabulary to catch typos
  matched <- vapply(raw_metric, function(r) {
    if (is.na(r)) return(NA_character_)
    if (r %in% ALL_METRICS) return(r)
    d <- adist(tolower(r), tolower(ALL_METRICS))
    if (min(d) <= 3) ALL_METRICS[which.min(d)] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  tibble(
    file_name = fname,
    parsed = !is.na(m[, 1]),
    prefix_word = m[, 2],
    prefix_sep = coalesce(m[, 3], ""),        # "" when there is no smoothing word
    smoothing_word = coalesce(m[, 4], ""),
    csv_infix = !is.na(m[, 5]) & m[, 5] != "",
    metric_raw = raw_metric,
    metric = matched,
    metric_exact = !is.na(raw_metric) & raw_metric %in% ALL_METRICS,
    track = as.integer(m[, 7]),
    per_track = matched %in% PER_TRACK_METRICS
  )
}

# Folders inside WORMLAB_DATA_FILES -> tibble of rings (present or empty).
list_ring_dirs <- function(include_repair = FALSE) {
  data_dir <- proj_path(CFG$paths$data_dir)
  rounds <- list.dirs(data_dir, recursive = FALSE)
  rings <- as.character(unlist(lapply(rounds, list.dirs, recursive = FALSE)))
  out <- tibble(ring_dir = rings,
                folder = file.path(basename(dirname(rings)), basename(rings)),
                repair_dir = is_repair_name(basename(rings)) | is_repair_name(basename(dirname(rings)))) |>
    bind_cols(parse_round_ring(strip_repair(basename(dirname(rings)))) |> select(round),
              parse_round_ring(strip_repair(basename(rings))) |> select(ring)) |>
    mutate(recording_id = make_recording_id(round, ring)) |>
    arrange(round, ring)
  if (include_repair) out else out |> filter(!repair_dir) |> select(-repair_dir)
}

# Every data file of one recording: its ring folder, any repair-named subfolder inside it, and any repair-named copy of
# the ring (or round) folder. Paths are absolute; `repaired` marks files from a repaired re-export.
recording_data_files <- function(rid, all_dirs = list_ring_dirs(include_repair = TRUE)) {
  d <- all_dirs |> filter(recording_id == rid)
  if (!nrow(d)) return(tibble(path = character(), repaired = logical()))
  sub <- unlist(lapply(d$ring_dir, function(x) { s <- list.dirs(x, recursive = FALSE); s[is_repair_name(basename(s))] }))
  dirs <- c(d$ring_dir, sub)
  p <- unlist(lapply(dirs, list.files, all.files = TRUE, no.. = TRUE, full.names = TRUE))
  p <- p[!dir.exists(p)]
  rel <- substring(p, nchar(proj_path(CFG$paths$data_dir)) + 2)
  tibble(path = p, repaired = is_repair_name(rel))
}

IGNORED_FILE_RE <- "^(\\.DS_Store|Thumbs\\.db|~\\$.*|\\._.*)$"
