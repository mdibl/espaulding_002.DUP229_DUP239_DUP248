# 1 - INGEST: validate names and metadata, read every WormLab export, QC the raw tracks.
#
# Inputs : WORMLAB_DATA_FILES/ (CSV exports), WORMLAB_METADATA/ (xlsx sheets), WORMLAB_PROJECT_FILES/*.wpr (settings only)
# Outputs: output/1_ingest/
#   INGEST_REPORT.md   one page: data status, file-naming problems, metadata discrepancies, raw track summary
#   recordings.csv     one row per recording: ID, plate (= round), ring, strain, data version (original / repaired),
#                      video, dates/times, conditions, scale
#   rename_files.csv   every file whose name is not in the standard form: current name -> suggested name, and why
#   (machine-only data for later steps goes to output/_cache/1_ingest/)
#
# Parts (each runs in its own scope; they communicate through the cache):
#   A. File names   pick each ring's data version (hand-repaired re-export with a 'repair' suffix if present, else
#                   the original export); parse every file name with one regex, check prefixes, metric names, track
#                   numbering, sequence names
#   B. Recordings   canonical recording table from metadata sheets, .wpr settings, video names; discrepancy log
#   C. Read data    read all CSV layouts (BOM, ragged rows, shifted Direction header) into tidy per-frame tables
#   D. Raw QC       per-frame flags (jumps, size outliers, low fit, near frame edge) and per-track QC summary
#   E. Report       INGEST_REPORT.md
#
# Runtime ~13 min, almost all in part C (network share). Later steps reuse the cache, so this step only needs rerunning
# when raw data or metadata change.

source(file.path(Sys.getenv("WORMLAB_ROOT", "."), "scripts", "R", "utils_ids.R"))
source(proj_path("scripts", "R", "utils_read.R"))
source(proj_path("scripts", "R", "utils_qc.R"))
RAW_FRAMES <- NULL

# ==== A. FILE NAMES =================================================================================================
local({

  log_msg("1A file names: scanning ", CFG$paths$data_dir)

  rings <- list_ring_dirs()

  # ---- per-file parse --------------------------------------------------------------------------
  all_dirs <- list_ring_dirs(include_repair = TRUE)
  files <- map_dfr(seq_len(nrow(rings)), function(i) {
    f <- recording_data_files(rings$recording_id[i], all_dirs)
    if (!nrow(f)) return(NULL)
    f |> mutate(recording_id = rings$recording_id[i], .before = 1)
  }) |>
    mutate(file_name = basename(path),
           folder = dirname(substring(path, nchar(proj_path(CFG$paths$data_dir)) + 2)), .before = path)

  # repaired re-exports (hand-repaired in WormLab, 'repair' suffix): a ring with any repaired data file uses only those
  data_versions <- files |> filter(!str_detect(file_name, IGNORED_FILE_RE)) |>
    group_by(recording_id) |>
    summarise(data_version = if (isTRUE(CFG$paths$prefer_repaired) && any(repaired)) "repaired" else "original",
              n_files_not_used = sum(repaired != (data_version == "repaired")), .groups = "drop")
  data_versions <- rings |> select(recording_id) |> left_join(data_versions, by = "recording_id") |>
    mutate(data_version = coalesce(data_version, "original"), n_files_not_used = coalesce(n_files_not_used, 0L))
  files <- files |> left_join(data_versions |> select(recording_id, data_version), by = "recording_id") |>
    filter(repaired == (data_version == "repaired") | str_detect(file_name, IGNORED_FILE_RE)) |>
    select(-data_version)
  log_msg(sum(data_versions$data_version == "repaired"), " of ", nrow(data_versions), " recordings use repaired re-exports")

  # system files directly under the data dir / round dirs too
  stray_top <- list.files(proj_path(CFG$paths$data_dir), all.files = TRUE, recursive = TRUE, no.. = TRUE)
  stray_top <- stray_top[str_detect(basename(stray_top), IGNORED_FILE_RE)]

  files <- files |>
    mutate(ignored = str_detect(file_name, IGNORED_FILE_RE)) |>
    bind_cols(parse_export_name(files$file_name) |> select(-file_name))

  log_msg("reading preambles of ", sum(!files$ignored), " files")
  pre <- map_dfr(files$path[!files$ignored], function(p) {
    pr <- tryCatch(read_preamble(p), error = function(e) NULL)
    if (is.null(pr) || is.na(pr$hdr_idx)) {
      return(tibble(path = p, title = NA, unit = NA, sequence = NA, bom = NA, layout = NA,
                    header_tracks = NA_character_, n_header_tracks = NA_integer_))
    }
    layout <- detect_layout(pr)
    hdr <- split_csv_line(pr$lines[pr$hdr_idx])
    trk <- switch(layout,
      A = hdr[-(1:2)], A_xy = unique(str_match(hdr[-(1:2)], "^([0-9]+) [xy]$")[, 2]),
      A_shift = hdr[-1], C = hdr[-1],
      B = str_match(pr$lines[pr$hdr_idx - 1], "(?:Worm|Track) ([0-9]+)")[, 2])
    trk <- str_trim(trk)
    tibble(path = p, title = pr$title, unit = pr$unit, sequence = pr$sequence, bom = pr$bom, layout = layout,
           header_tracks = paste(trk, collapse = ","), n_header_tracks = length(trk))
  })
  files <- files |> left_join(pre, by = "path")

  # Export batches as WormLab writes them (inferred from shared prefixes/timestamps): position/speed vs everything else.
  export_group_of <- function(metric) if_else(metric %in% POSITION_BATCH, "position_speed", "body_shape")

  # round numbers >= 10 may be written with 3 digits (ROUND010)
  std_seq_re <- "^DAY[0-9]{2}_ROUND[0-9]{2,3}_RING[0-9]{2}_VIDEO[0-9]{4}-[0-9]{2}-[0-9]{2}_T_[0-9]{2}_[0-9]{2}_[0-9]{2}\\.AVI$"

  files <- files |>
    mutate(
      seq_recording_id = canon_id(sequence),
      norm_key = paste(recording_id, metric, coalesce(as.character(track), "")),
      issues = pmap_chr(list(ignored, parsed, prefix_sep, smoothing_word, csv_infix, metric, metric_exact,
                             sequence, seq_recording_id, recording_id, layout, per_track),
        function(ignored, parsed, sep, smooth, infix, metric, exact, sequence, seq_id, rec_id, layout, per_track) {
          if (ignored) return("ignored_system_file")
          iss <- character()
          if (!parsed) return("unparseable_name")
          if (nzchar(smooth)) {   # separator checks apply only when a smoothing word is present
            if (sep == "") iss <- c(iss, "prefix_missing_underscore (BatchExport not BatchExport_)")
            if (str_detect(sep, "\\.")) iss <- c(iss, sprintf("prefix_stray_dot ('BatchExport%s')", sep))
            if (nchar(sep) > 1 && !str_detect(sep, "\\.")) iss <- c(iss, "prefix_extra_separator")
          }
          if (smooth != SMOOTHING_WORD) iss <- c(iss, sprintf("smoothing_word_variant (%s)", if (nzchar(smooth)) smooth else "none"))
          if (is.na(metric)) iss <- c(iss, "unknown_metric")
          else if (!exact) iss <- c(iss, "metric_name_typo")
          if (is.na(layout)) iss <- c(iss, "no_header_found")
          if (is.na(sequence)) iss <- c(iss, "no_sequence_name")
          else {
            if (!identical(seq_id, rec_id)) iss <- c(iss, sprintf("sequence_name_mismatch (%s)", seq_id))
            if (str_detect(sequence, "__")) iss <- c(iss, "sequence_name_double_underscore")
            if (!str_detect(toupper(sequence), std_seq_re) && !str_detect(sequence, "__")) iss <- c(iss, "sequence_name_nonstandard")
            if (str_remove(sequence, "\\.avi$") != toupper(str_remove(sequence, "\\.avi$"))) iss <- c(iss, "sequence_name_mixed_case (Day01_Round01 vs DAY01_ROUND01)")
          }
          paste(iss, collapse = "; ")
        })
    ) |>
    group_by(norm_key) |>
    mutate(issues = if_else(!ignored & n() > 1, str_c(issues, if_else(issues == "", "", "; "), "duplicate_after_normalisation"), issues)) |>
    ungroup() |>
    mutate(n_issues = if_else(issues == "", 0L, str_count(issues, ";") + 1L))

  # ---- per-ring checks ---------------------------------------------------------------------------
  data_files <- files |> filter(!ignored, parsed)

  ring_check <- function(rec, folder) {
    d <- data_files |> filter(recording_id == rec)
    if (!nrow(d)) {
      return(tibble(recording_id = rec, folder = folder, status = "missing", n_files = 0L,
                    ring_issues = "empty_folder: recording has no exported data"))
    }
    per_ring <- d |> filter(!per_track)
    missing_m <- setdiff(PER_RING_METRICS, per_ring$metric)
    extra_m <- per_ring |> count(metric) |> filter(n > 1) |> pull(metric)

    pt <- d |> filter(per_track)
    tr_by_type <- split(pt$track, pt$metric)
    n_by_type <- map_int(PER_TRACK_METRICS, ~ length(tr_by_type[[.x]] %||% integer()))
    names(n_by_type) <- PER_TRACK_METRICS
    all_tr <- sort(unique(pt$track))
    n_max <- if (length(all_tr)) max(all_tr) else 0L
    gaps <- setdiff(seq_len(n_max), all_tr)
    mismatch_tracks <- all_tr[map_lgl(all_tr, function(t) !all(map_lgl(tr_by_type, ~ t %in% .x)))]

    hdr_n <- function(m) d |> filter(metric == m) |> pull(n_header_tracks) |> first()
    n_len <- hdr_n("Length"); n_pos <- hdr_n("Position"); n_ts <- hdr_n("Track Summary"); n_bs <- hdr_n("Body & shape Statistics")
    hdr_counts <- per_ring |> filter(!is.na(n_header_tracks)) |> distinct(n_header_tracks) |> pull()

    # Track Summary vs Body & shape: identical per-track mean length/width/area => same export track IDs
    ts_path <- d |> filter(metric == "Track Summary") |> pull(path) |> first()
    bs_path <- d |> filter(metric == "Body & shape Statistics") |> pull(path) |> first()
    agree <- NA
    max_diff <- NA_real_
    if (!is.na(ts_path) && !is.na(bs_path)) {
      ts <- long_from_C(read_wormlab(ts_path)$data)
      bs <- long_from_C(read_wormlab(bs_path)$data)
      cmp <- inner_join(
        ts |> filter(str_detect(stat, "^Mean (Worm Length|Width|Area)")) |>
          mutate(stat = str_extract(stat, "Length|Width|Area")) |> select(track, stat, ts = value),
        bs |> filter(stat %in% c("Length", "Width", "Area")) |> select(track, stat, bs = value),
        by = c("track", "stat"))
      max_diff <- max(abs(cmp$ts - cmp$bs), na.rm = TRUE)
      agree <- nrow(cmp) == 3 * n_ts && max_diff < 0.01
    }

    # WormLab writes two export batches per ring: body/shape metrics and position/speed metrics.
    # A prefix difference *between* batches is expected-ish; a difference *within* a batch means a renamed file.
    # '.csv_' in a name is ignored (WormLab adds it to some exports but not others); only the prefix before it counts
    d <- d |> mutate(style = paste0("BatchExport", prefix_sep, smoothing_word, "_"),
                     export_group = export_group_of(metric))
    styles <- d |> count(style) |> mutate(s = paste0(style, " (", n, ")")) |> pull(s)
    group_styles <- d |> distinct(export_group, style) |> count(export_group) |> filter(n > 1) |> pull(export_group)
    between <- d |> distinct(export_group, style) |> group_by(export_group) |> summarise(style = paste(style, collapse = "+")) |>
      mutate(s = paste0(export_group, ": ", style)) |> pull(s)
    seqs <- unique(na.omit(d$sequence))

    iss <- c(
      if (length(missing_m)) paste0("missing_metrics: ", paste(missing_m, collapse = ", ")),
      if (length(extra_m)) paste0("duplicated_metrics: ", paste(extra_m, collapse = ", ")),
      if (length(unique(n_by_type)) > 1) paste0("per_track_count_mismatch: ", paste(names(n_by_type), n_by_type, sep = "=", collapse = ", ")),
      if (length(mismatch_tracks)) paste0("tracks_missing_some_per_track_types: ", paste(mismatch_tracks, collapse = ",")),
      if (length(gaps)) paste0("track_number_gaps: ", paste(gaps, collapse = ",")),
      if (length(hdr_counts) > 1) paste0("header_track_counts_differ_across_metrics: ", paste(hdr_counts, collapse = "/")),
      if (!is.na(n_ts) && n_ts != n_max) sprintf("track_summary_count(%d)_vs_per_track_files(%d)", n_ts, n_max),
      if (length(group_styles)) paste0("mixed_prefix_within_export_batch: ", paste(styles, collapse = " | ")),
      if (length(styles) > 1 && !length(group_styles)) paste0("export_batches_use_different_prefixes: ", paste(between, collapse = " | ")),
      if (length(seqs) > 1) paste0("multiple_sequence_names: ", paste(seqs, collapse = " | ")),
      if (isFALSE(agree)) sprintf("track_summary_vs_body_shape_disagree (max diff %.3f)", max_diff)
    )
    tibble(recording_id = rec, folder = folder, status = "present", n_files = nrow(d),
           n_per_ring_files = nrow(per_ring), n_missing_metrics = length(missing_m),
           n_center_points = n_by_type[["Center Points"]], n_bending_multi = n_by_type[["Bending Angles - Multiple"]],
           n_curvature_map = n_by_type[["Curvature Map"]], max_track = n_max,
           header_tracks_length = n_len, header_tracks_position = n_pos, header_tracks_track_summary = n_ts,
           header_tracks_body_shape = n_bs,
           summary_vs_body_shape_agree = agree, summary_vs_body_shape_max_diff = max_diff,
           prefix_styles = paste(styles, collapse = " | "), sequence_name = paste(seqs, collapse = " | "),
           ring_issues = paste(iss, collapse = "; "))
  }

  ring_summary <- map2_dfr(rings$recording_id, rings$folder, ring_check)

  # ---- other folders: project / video / scale / metadata names ------------------------------------
  other_dirs <- c(CFG$paths$project_dir, CFG$paths$video_dir, "WORMLAB_SCALE_IMAGES", CFG$paths$metadata_dir)
  other <- map_dfr(other_dirs, function(dd) {
    f <- list.files(proj_path(dd), all.files = TRUE, no.. = TRUE)
    tibble(folder = dd, file_name = f)
  }) |>
    mutate(
      ignored = str_detect(file_name, IGNORED_FILE_RE),
      recording_id = if_else(ignored | folder == CFG$paths$metadata_dir, NA_character_, canon_id(file_name)),
      issues = pmap_chr(list(folder, file_name, ignored), function(folder, fn, ig) {
        if (ig) return("ignored_system_or_lock_file")
        iss <- character()
        if (str_detect(fn, "__")) iss <- c(iss, "double_underscore")
        if (str_detect(fn, "RING_[0-9]")) iss <- c(iss, "extra_underscore_in_RING_nn")
        if (folder %in% c(CFG$paths$project_dir, CFG$paths$video_dir) &&
            !str_detect(fn, "^DAY[0-9]{2}_ROUND[0-9]{2,3}_RING[0-9]{2}_")) iss <- c(iss, "nonstandard_id_pattern")
        paste(iss, collapse = "; ")
      })
    )
  # duplicate project files mapping to the same recording + extension
  other <- other |>
    mutate(ext = str_extract(file_name, "(\\.000)?\\.[a-z0-9]+$")) |>
    group_by(folder, recording_id, ext) |>
    mutate(issues = if_else(!is.na(recording_id) & n() > 1,
                            str_c(issues, if_else(issues == "", "", "; "), "duplicate_file_for_recording"), issues)) |>
    ungroup()

  # ---- rename suggestions: one row per file whose name is not in the standard form ------------------
  # Files are identified by metric (and track number) only. WormLab puts '.csv_' after the prefix in some exports and not
  # in others; that is never flagged, and a suggested name keeps whatever the file already has. Everything else
  # (underscore, smoothing word, stray dot, metric spelling) must match the standard form.
  df <- files |> filter(!ignored, parsed, !is.na(metric)) |>
    mutate(suggested_name = paste0(CANON_PREFIX, if_else(csv_infix, ".csv", ""), "_", metric,
                                   if_else(per_track, paste0("Track_", track), ""), ".csv"),
           problem = pmap_chr(list(prefix_sep, smoothing_word, metric_exact), function(sep, sm, exact) {
             paste(c(if (nzchar(sm) && sep == "") "missing underscore after BatchExport",
                     if (nzchar(sm) && str_detect(sep, "\\.")) sprintf("stray '%s' after BatchExport", sep),
                     if (sm != SMOOTHING_WORD) sprintf("%s instead of %s", if (nzchar(sm)) sm else "no smoothing word",
                                                       if (nzchar(SMOOTHING_WORD)) SMOOTHING_WORD else "no smoothing word"),
                     if (!exact) "metric name misspelled"), collapse = "; ")
           }))
  df <- df |> mutate(suggested_name = if_else(repaired, str_replace(suggested_name, "\\.csv$", paste0(coalesce(repair_token(file_name), "_repair"), ".csv")), suggested_name))
  rename_data <- df |> filter(strip_repair(file_name) != strip_repair(suggested_name)) |>
    transmute(folder = file.path(CFG$paths$data_dir, folder), current_name = file_name, suggested_name, problem)
  rename_other <- other |> filter(!ignored, issues != "") |>
    mutate(suggested_name = if_else(str_detect(issues, "duplicate_file_for_recording") & str_detect(file_name, "RING_[0-9]"),
                                    NA_character_, str_replace_all(str_replace_all(file_name, "__+", "_"), "RING_([0-9])", "RING\\1")),
           problem = str_replace_all(issues, c("double_underscore" = "double underscore", "extra_underscore_in_RING_nn" = "extra underscore in RING_nn",
                                               "nonstandard_id_pattern" = "name does not start DAYdd_ROUNDdd_RINGdd_",
                                               "duplicate_file_for_recording" = "second project file for the same recording (keep one)"))) |>
    mutate(suggested_name = if_else(is.na(suggested_name), "(duplicate: archive or delete)", suggested_name)) |>
    transmute(folder, current_name = file_name, suggested_name, problem)
  rename <- bind_rows(rename_data, rename_other) |> filter(suggested_name != current_name)
  write_table(rename, 1, "rename_files.csv")

  save_cache(files, 1, "filename_validation.rds")
  save_cache(ring_summary, 1, "filename_ring_checks.rds")
  save_cache(list(other = other, rename = rename, stray_top = stray_top, rings = rings,
                  data_versions = data_versions), 1, "filename_extra.rds")
  log_msg("1A done: ", sum(files$n_issues > 0), " files with issues; ", nrow(rename), " files to rename")
})

# ==== B. RECORDING TABLE ============================================================================================
local({
  suppressPackageStartupMessages(suppressWarnings({ library(readxl); library(xml2) }))

  log_msg("1B recording table")
  md <- proj_path(CFG$paths$metadata_dir)
  mf <- CFG$metadata_files

  # ---- design skeleton -------------------------------------------------------------------------
  design <- expand_grid(round = seq_len(CFG$design$n_rounds), ring = seq_len(CFG$design$n_rings)) |>
    mutate(day = day_of_round(round),
           recording_id = make_recording_id(round, ring))

  excel_date <- function(x) {
    if (inherits(x, c("POSIXct", "Date"))) return(as.Date(x))
    as.Date(as.numeric(x), origin = "1899-12-30")
  }

  # ---- samplesheets ------------------------------------------------------------------------------
  # the date column may be called "Date" or e.g. "Date Imaged": the first column whose name starts with "Date"
  read_sheet <- function(f) {
    x <- read_excel(file.path(md, f))
    dc <- grep("^Date", names(x), value = TRUE)[1]
    x$sheet_date <- if (is.na(dc)) as.Date(NA) else excel_date(x[[dc]])
    x
  }
  blinded <- read_sheet(mf$blinded) |>
    transmute(round = as.integer(Round), ring = as.integer(Ring), cipher_blinded = Cipher,
              samplesheet_date_blinded = sheet_date)
  unblinded <- read_sheet(mf$unblinded) |>
    transmute(round = as.integer(Round), ring = as.integer(Ring), genotype = Genotype, cipher = Cipher,
              samplesheet_date = sheet_date)

  # each ring's cipher comes from the sample sheets (any letter; ciphers can differ between rounds)
  ring_cipher <- full_join(unblinded |> select(round, ring, cipher), blinded |> select(round, ring, cipher_blinded),
                           by = c("round", "ring")) |>
    transmute(round, ring, cipher_ = coalesce(cipher, cipher_blinded))

  # ---- conditions sheet: per-ring values are packed into one cell as "A: ...B: ...\r\nC: ..." ---------
  # A cipher is a capital letter followed by ':' that is not part of a word (a time such as 12:10B: is fine).
  split_by_cipher <- function(x) {
    x <- str_replace_all(coalesce(x, ""), "[\r\n]+", " ")
    m <- str_match_all(x, "(?<![A-Za-z])([A-Z]):\\s*(.*?)(?=(?<![A-Za-z])[A-Z]:|$)")[[1]]
    setNames(str_trim(m[, 3]), m[, 2])
  }
  hhmm <- function(x) str_extract(x, "[0-9]{1,2}:[0-9]{2}")   # 24h times, sometimes with a redundant AM/PM suffix

  cond_raw <- read_excel(file.path(md, mf$conditions))
  if (ncol(cond_raw) != 10) stop("Conditions sheet has ", ncol(cond_raw), " columns; expected 10 in this order: date plated, ",
                                 "time plated, date put in ring, time put in ring, time imaged, acclimation, temperature, ",
                                 "strain notes, general notes, repair notes")
  # temperature unit from the column header ("Temperature F°" or "Temperature C°"); stored in Celsius
  temp_is_f <- str_detect(names(cond_raw)[7], "F")
  names(cond_raw) <- c("plated_date_raw", "plated_time", "put_in_ring_date", "put_in_ring_time", "imaged_time",
                       "acclimation", "temperature", "strain_notes", "general_notes", "repair_notes")
  cond_round <- cond_raw |>
    mutate(round = as.integer(str_match(plated_date_raw, "Round #?\\s*([0-9]+)")[, 2]),
           plated_date = as.Date(str_extract(plated_date_raw, "[0-9]{4}-[0-9]{2}-[0-9]{2}")),
           put_in_ring_date = excel_date(put_in_ring_date),
           temperature_c = as.numeric(str_extract(temperature, "[0-9.]+")),
           temperature_c = if (temp_is_f) round((temperature_c - 32) * 5 / 9, 1) else temperature_c,
           scale_conditions = as.numeric(str_extract(repair_notes, "[0-9]+\\.[0-9]+")))

  # Split free-text notes into paragraphs and attach each paragraph to the ring(s) it names.
  ring_notes <- function(notes, ring, cipher) {
    if (is.na(notes)) return(NA_character_)
    paras <- str_split(notes, "\r?\n\r?\n")[[1]] |> str_squish()
    paras <- paras[nzchar(paras)]
    pat <- sprintf("Ring #?\\s*%d\\b|For all Round", ring)
    if (!is.na(cipher)) pat <- sprintf("%s|Strain %s\\b|^%s\\b", pat, cipher, cipher)
    hit <- str_detect(paras, regex(pat))
    if (!any(hit)) NA_character_ else paste(paras[hit], collapse = " || ")
  }

  cond <- cond_round |>
    select(round, plated_date, put_in_ring_date, temperature_c, scale_conditions, general_notes,
           plated_time, put_in_ring_time, imaged_time, acclimation) |>
    mutate(across(c(plated_time, put_in_ring_time, imaged_time, acclimation), ~ map(.x, split_by_cipher))) |>
    crossing(ring = seq_len(CFG$design$n_rings)) |>
    left_join(ring_cipher, by = c("round", "ring")) |>
    mutate(plated_time = hhmm(map2_chr(plated_time, cipher_, ~ .x[.y] %||% NA_character_)),
           put_in_ring_time = hhmm(map2_chr(put_in_ring_time, cipher_, ~ .x[.y] %||% NA_character_)),
           imaged_time_conditions = hhmm(map2_chr(imaged_time, cipher_, ~ .x[.y] %||% NA_character_)),
           acclimation_min = as.numeric(str_extract(map2_chr(acclimation, cipher_, ~ .x[.y] %||% NA_character_), "[0-9.]+")),
           notes = pmap_chr(list(general_notes, ring, cipher_), ring_notes),
           expected_note = str_extract(notes, "[Oo]nly had [0-9]+ [A-Za-z0-9]+ worms")) |>
    select(-imaged_time, -acclimation, -cipher_, -general_notes)

  # ---- .wpr project settings ---------------------------------------------------------------------------
  wpr_files <- list.files(proj_path(CFG$paths$project_dir), pattern = "\\.wpr$", full.names = TRUE)
  read_wpr <- function(p) {
    x <- read_xml(p)
    seqn <- xml_find_first(x, "//wormSequence")
    src <- xml_find_first(x, "//sourceInfo")
    tc <- xml_children(xml_find_first(x, "//trackingConfig"))
    tc <- tc[xml_has_attr(tc, "value")]
    labels <- xml_find_all(x, "//wormSequenceLabel")
    roi <- tibble()
    for (lb in labels) {
      v <- as.numeric(xml_attr(xml_find_all(lb, "regionPropt"), "value"))
      if (length(v) >= 6) roi <- bind_rows(roi, tibble(label = xml_attr(lb, "tag"), region_type = xml_attr(lb, "regionType"),
                                                       idx = seq_along(v), value = v))
    }
    list(
      row = tibble(
        wpr_file = basename(p),
        wpr_software = xml_attr(xml_find_first(x, "//SoftwareVersion"), "id"),
        wpr_sequence_name = xml_attr(seqn, "name"),
        wpr_source_wdf = xml_attr(seqn, "SourceFile"),
        wpr_video_path = xml_attr(xml_find_first(x, "//imageSequenceFile"), "path"),
        scale_um_per_px = as.numeric(xml_attr(seqn, "scaling")),
        scale_measured = xml_attr(seqn, "ScalingMeasured") == "1",
        fps = as.numeric(xml_attr(src, "capturedFramerate")),
        frame_width_px = as.integer(xml_attr(src, "framewidth")),
        frame_height_px = as.integer(xml_attr(src, "frameheight")),
        n_labels = length(labels),
        has_roi = nrow(roi) > 0),
      tc = tibble(wpr_file = basename(p), setting = xml_name(tc), value = xml_attr(tc, "value")),
      roi = if (nrow(roi)) mutate(roi, wpr_file = basename(p)) else NULL)
  }
  wpr <- map(wpr_files, read_wpr)
  wpr_tbl <- map_dfr(wpr, "row") |> mutate(recording_id = canon_id(wpr_file))
  wpr_tc <- map_dfr(wpr, "tc") |> mutate(recording_id = canon_id(wpr_file))
  wpr_roi <- map_dfr(wpr, "roi")   # empty when no project has a drawn region of interest (only cached, not used later)
  if (nrow(wpr_roi)) wpr_roi <- wpr_roi |> mutate(recording_id = canon_id(wpr_file))

  key_settings <- c("thresholdLevel", "minArea", "maxArea", "minLength", "maxLength", "minWidth", "maxWidth",
                    "positionTolerance", "shapeTolerance", "interactionModel", "trackingBeforeTrackTermination",
                    "useBackTracking", "detectionFrequency", "useLabeledRegionForTRacking", "trackingStartFrame",
                    "trackingEndFrame", "UsecontourSmoothing", "useMinimalTrackLength")
  wpr_wide <- wpr_tc |> filter(setting %in% key_settings) |>
    mutate(value = suppressWarnings(as.numeric(value))) |>
    pivot_wider(id_cols = recording_id, names_from = setting, values_from = value, names_prefix = "wpr_")
  # settings that differ between projects are the interesting ones
  varying <- wpr_tc |> group_by(setting) |> summarise(n_values = n_distinct(value), values = paste(sort(unique(value)), collapse = " / ")) |>
    filter(n_values > 1)

  # ---- other files ---------------------------------------------------------------------------------
  list_ids <- function(dir, pattern) {
    f <- list.files(proj_path(dir), pattern = pattern)
    tibble(file = f, recording_id = canon_id(f))
  }
  videos <- list_ids(CFG$paths$video_dir, "\\.avi$") |>
    mutate(video_datetime = ymd_hms(str_replace(str_match(file, "VIDEO([0-9-]+_T_[0-9_]+)")[, 2], "_T_", " ") |>
                                      str_replace_all("_", ":"), tz = "UTC")) |>
    group_by(recording_id) |> summarise(video_file = paste(file, collapse = " | "), video_datetime = first(video_datetime))
  wdfs <- list_ids(CFG$paths$project_dir, "\\.wdf$") |>
    group_by(recording_id) |> summarise(wdf_files = paste(file, collapse = " | "), n_wdf = n())

  fv <- read_rds_out(1, "filename_validation.rds")
  ring_dirs <- list_ring_dirs() |> select(recording_id, data_folder = folder)
  data_versions <- read_rds_out(1, "filename_extra.rds")$data_versions |> select(recording_id, data_version)
  data_status <- fv |> filter(!ignored) |> group_by(recording_id) |>
    summarise(n_data_files = n(), sequence_name_in_files = paste(unique(na.omit(sequence)), collapse = " | "),
              n_tracks_exported = max(track, na.rm = TRUE))

  # ---- assemble -------------------------------------------------------------------------------------
  recordings <- design |>
    left_join(unblinded, by = c("round", "ring")) |>
    left_join(blinded, by = c("round", "ring")) |>
    left_join(cond, by = c("round", "ring")) |>
    left_join(ring_dirs, by = "recording_id") |>
    left_join(data_status, by = "recording_id") |>
    left_join(data_versions, by = "recording_id") |>
    left_join(wpr_tbl, by = "recording_id") |>
    left_join(wpr_wide, by = "recording_id") |>
    left_join(wdfs, by = "recording_id") |>
    left_join(videos, by = "recording_id") |>
    mutate(
      data_status = if_else(coalesce(n_data_files, 0L) > 0, "present", "missing"),
      n_data_files = coalesce(n_data_files, 0L),
      recording_date = as.Date(video_datetime),
      imaged_time_video = format(video_datetime, "%H:%M"),
      frame_interval_s = 1 / fps,
      scale_matches_conditions = abs(scale_um_per_px - scale_conditions) <= CFG$recording$scale_tolerance,
      samplesheet_date_matches_video = samplesheet_date == recording_date,
      samplesheet_date_matches_plating = samplesheet_date == plated_date,
      put_in_ring_date_matches_video = put_in_ring_date == recording_date,
      cipher_consistent = cipher == cipher_blinded,
      genotype_known = !is.na(genotype) & genotype %in% unlist(CFG$design$strains),
      imaged_time_matches_video = imaged_time_conditions == imaged_time_video,
      minutes_in_ring_before_video = as.numeric(difftime(video_datetime,
        ymd_hm(paste(put_in_ring_date, put_in_ring_time), tz = "UTC"), units = "mins")),
      wpr_sequence_matches_files = canon_id(wpr_sequence_name) == recording_id &
        (data_status == "missing" | toupper(wpr_sequence_name) == toupper(sequence_name_in_files))
    ) |>
    relocate(recording_id, day, round, ring, cipher, genotype, data_status, data_folder, sequence_name_in_files,
             wpr_file, wdf_files, video_file, recording_date, video_datetime) |>
    arrange(round, ring)

  # ---- discrepancy log --------------------------------------------------------------------------------
  chk <- function(flag, what) recordings |> filter(!coalesce(flag, TRUE)) |> transmute(recording_id, issue = what)
  issues <- bind_rows(
    recordings |> filter(data_status == "missing") |> transmute(recording_id, issue = "no exported data (folder empty)"),
    chk(recordings$samplesheet_date_matches_video,
        "samplesheet Date != video date (samplesheet Date equals the L4 plating date)"),
    chk(recordings$put_in_ring_date_matches_video, "conditions 'Date Put in Ring' != video date"),
    chk(recordings$scale_matches_conditions, "wpr scaling != conditions-sheet scale"),
    chk(recordings$cipher_consistent, "cipher differs between blinded and unblinded sample sheets (or is missing)"),
    recordings |> filter(!genotype_known) |>
      transmute(recording_id, issue = if_else(is.na(genotype), "no genotype in the unblinded sample sheet (excluded from step 4)",
                                              sprintf("genotype '%s' is not in config design.strains (excluded from step 4)", genotype))),
    chk(recordings$imaged_time_matches_video, "conditions 'Time Imaged' != video file timestamp (HH:MM)"),
    chk(recordings$wpr_sequence_matches_files, "wpr sequence name != sequence name in exported files"),
    recordings |> filter(n_wdf > 1) |> transmute(recording_id, issue = paste("multiple .wdf files:", wdf_files)),
    recordings |> filter(acclimation_min != median(acclimation_min, na.rm = TRUE)) |>
      transmute(recording_id, issue = sprintf("acclimation %g min (typical %g)", acclimation_min, median(recordings$acclimation_min, na.rm = TRUE))),
    recordings |> filter(!is.na(expected_note)) |> transmute(recording_id, issue = paste("conditions note:", expected_note)),
    tibble(recording_id = NA_character_,
           issue = paste0("wpr tracking settings that vary between projects: ",
                          paste0(varying$setting, " [", varying$values, "]", collapse = "; ")))
  ) |> arrange(recording_id)

  save_cache(recordings, 1, "recordings.rds")
  write_table(recordings |> transmute(recording_id, day, plate = round, ring, cipher, genotype, data_status, data_version, video_file, video_datetime,
                                      plated_date, put_in_ring_date, put_in_ring_time, imaged_time_conditions, acclimation_min,
                                      minutes_in_ring_before_video = round(minutes_in_ring_before_video, 1), temperature_c,
                                      scale_um_per_px, fps, frame_width_px, frame_height_px, wormlab_threshold = wpr_thresholdLevel,
                                      n_tracks_exported, notes),
              1, "recordings.csv")
  save_cache(list(wpr_tc = wpr_tc, wpr_roi = wpr_roi, varying = varying), 1, "wpr_settings.rds")
  save_cache(issues, 1, "metadata_issues.rds")
  log_msg("1B done: ", nrow(recordings), " recordings (", sum(recordings$data_status == "present"), " with data); ",
          nrow(issues), " metadata issues")
})

# ==== C. READ ALL EXPORTS ===========================================================================================
local({

  log_msg("1C reading exports")
  fv <- read_rds_out(1, "filename_validation.rds") |>
    filter(!ignored, parsed, !is.na(metric))
  recs <- read_rds_out(1, "recordings.rds")

  # column names for per-frame scalar metrics
  SCALAR_COLS <- c(
    "Area" = "area_um2", "Bending Angle - Mid-Point" = "bend_mid_deg", "Fit" = "fit", "Length" = "length_um",
    "Omega Bend" = "omega_bend", "Wavelength" = "wavelength_um", "Width" = "width_um", "Direction" = "direction_deg",
    "Mobility" = "mobility", "Moving Average Speed" = "mavg_speed_um_s", "Pirouette" = "pirouette",
    "Reversal" = "reversal", "Smoothed Speed" = "smoothed_speed_um_s", "Speed" = "speed_um_s",
    # WormLab swimming metrics (per frame; columns stay empty if a dataset was exported without them)
    "Activity" = "activity", "Wave Initiation Rate" = "wave_init_per_min", "Dynamic Amplitude (Stretch)" = "stretch_per_mm",
    "Asymmetry" = "asymmetry_per_mm", "Self Contact Dist" = "self_contact_mm"
  )
  SUMMARY_METRICS <- c("Track Summary", "Body & shape Statistics", "Position Speed Statistics", "Swimming Statistics")

  n_cores <- max(1L, min(6L, parallel::detectCores() - 1L))

  read_one <- function(i) {
    r <- fv[i, ]
    res <- tryCatch(read_wormlab(r$path), error = function(e) e)
    if (inherits(res, "error")) return(list(inv = tibble(recording_id = r$recording_id, file_name = r$file_name,
                                                         metric = r$metric, track = r$track, read_error = conditionMessage(res))))
    d <- res$data
    inv <- tibble(
      recording_id = r$recording_id, file_name = r$file_name, metric = r$metric, track_in_name = r$track,
      layout = res$layout, title = res$meta$title, unit = res$meta$unit, bom = res$meta$bom,
      header_line = res$meta$header_line, n_rows = nrow(d), n_cols = ncol(d), n_header_tracks = length(res$tracks),
      n_ragged_rows = res$meta$n_ragged,
      frame_min = if ("frame" %in% names(d)) min(d$frame) else NA_integer_,
      frame_max = if ("frame" %in% names(d)) max(d$frame) else NA_integer_,
      dt_median = if ("time" %in% names(d) && nrow(d) > 1) median(diff(d$time)) else NA_real_,
      frames_missing_in_sequence = if ("frame" %in% names(d)) (max(d$frame) - min(d$frame) + 1L) - n_distinct(d$frame) else NA_integer_,
      n_nonempty_cells = sum(!is.na(as.matrix(d[, !names(d) %in% c("frame", "time", "stat"), with = FALSE]))),
      read_error = NA_character_
    )
    out <- list(inv = inv)
    m <- r$metric
    if (m == "Position") {
      out$pos <- long_from_Axy(d)
    } else if (m %in% names(SCALAR_COLS)) {
      out$scalar <- long_from_A(d, "value")[, metric := SCALAR_COLS[[m]]]
    } else if (m %in% SUMMARY_METRICS) {
      out$summary <- long_from_C(d)[, source := m]
    } else if (m %in% PER_TRACK_METRICS) {
      vcols <- setdiff(names(d), c("frame", "time"))
      keep <- d[rowSums(!is.na(d[, ..vcols])) > 0]
      keep[, track := res$tracks]
      out$per_track <- keep
    }
    out$recording_id <- r$recording_id
    out$metric <- m
    out
  }

  log_msg("reading ", nrow(fv), " files on ", n_cores, " cores")
  res <- parallel::mclapply(seq_len(nrow(fv)), read_one, mc.cores = n_cores, mc.preschedule = FALSE)
  errs <- vapply(res, function(x) inherits(x, "try-error"), logical(1))
  if (any(errs)) stop("Worker errors: ", paste(fv$file_name[errs], collapse = ", "))

  inventory <- map_dfr(res, "inv")
  if (any(!is.na(inventory$read_error))) warning("Read errors in ", sum(!is.na(inventory$read_error)), " files")
  log_msg("files read; assembling tables")

  stamp <- function(x, rid) { if (is.null(x)) return(NULL); x[, recording_id := rid]; x }

  # ---- per-frame scalar table -----------------------------------------------------------------------
  pos <- rbindlist(lapply(res, function(x) stamp(x$pos, x$recording_id)))
  setnames(pos, c("x", "y"), c("x_um", "y_um"))
  scalar <- rbindlist(lapply(res, function(x) stamp(x$scalar, x$recording_id)), fill = TRUE)
  num_metrics <- setdiff(unname(SCALAR_COLS), c("mobility", "reversal", "omega_bend"))

  # categorical metrics are strings; numeric metrics come in as numeric or character depending on file
  scalar_num <- scalar[metric %in% num_metrics][, value := suppressWarnings(as.numeric(value))]
  scalar_chr <- scalar[!metric %in% num_metrics][, value := as.character(value)]
  # time is NOT a key: Direction stores it rounded to 3 dp, so keying on it would split frames
  wide_num <- dcast(scalar_num, recording_id + track + frame ~ metric, value.var = "value")
  wide_chr <- dcast(scalar_chr, recording_id + track + frame ~ metric, value.var = "value")

  frames <- merge(pos[, .(recording_id, track, frame, time, x_um, y_um)],
                  wide_num, by = c("recording_id", "track", "frame"), all = TRUE)
  frames <- merge(frames, wide_chr, by = c("recording_id", "track", "frame"), all = TRUE)
  # time is identical across files for the same frame (Direction rounds it to 3 dp) -> take it from the frame index
  fps_tbl <- recs |> select(recording_id, fps)
  frames <- merge(frames, as.data.table(fps_tbl), by = "recording_id", all.x = TRUE)
  frames[, time := (frame - 1L) / fps][, fps := NULL]
  frames[, has_position := !is.na(x_um)]
  frames[, reversal := if_else(has_position, coalesce(reversal == "Reversal", FALSE), NA)]
  frames[, omega_bend := if_else(has_position, coalesce(omega_bend == "Omega Bend", FALSE), NA)]
  frames[, mobility := factor(mobility, levels = c("F", "R", "I"), labels = c("forward", "reverse", "idle"))]
  for (col in setdiff(unname(SCALAR_COLS), names(frames))) frames[, (col) := NA]
  setcolorder(frames, c("recording_id", "track", "frame", "time", "has_position", "x_um", "y_um", unname(SCALAR_COLS)))
  setorder(frames, recording_id, track, frame)

  # ---- per-track files -------------------------------------------------------------------------------
  per_track <- function(m) {
    x <- rbindlist(lapply(res[vapply(res, function(z) identical(z$metric, m), logical(1))],
                          function(z) stamp(z$per_track, z$recording_id)), fill = TRUE)
    setcolorder(x, c("recording_id", "track", "frame", "time"))
    setorder(x, recording_id, track, frame)
    x[, time := NULL]
    x
  }
  midline <- per_track("Center Points")
  bend_multi <- per_track("Bending Angles - Multiple")
  curvature <- per_track("Curvature Map")

  summary_wm <- rbindlist(lapply(res, function(x) stamp(x$summary, x$recording_id)))
  setcolorder(summary_wm, c("recording_id", "source", "track", "stat"))

  # ---- consistency: frames present per track in each source -------------------------------------------
  presence <- Reduce(function(a, b) merge(a, b, by = c("recording_id", "track"), all = TRUE), list(
    frames[has_position == TRUE, .(n_position = .N, first_frame = min(frame), last_frame = max(frame)), by = .(recording_id, track)],
    frames[!is.na(length_um), .(n_length = .N), by = .(recording_id, track)],
    frames[!is.na(speed_um_s), .(n_speed = .N), by = .(recording_id, track)],
    midline[!is.na(x_p1), .(n_center_points = .N), by = .(recording_id, track)],
    curvature[, .(n_curvature = .N), by = .(recording_id, track)],
    summary_wm[source == "Track Summary" & stat == "Track duration (s)", .(wormlab_duration_s = value), by = .(recording_id, track)]
  ))
  presence[, consistent := n_position == n_length & n_position == n_center_points & n_position == n_speed]

  # ---- recording summary ------------------------------------------------------------------------------
  rec_frames <- inventory |> filter(metric == "Position") |> select(recording_id, frame_min, frame_max, dt_median)
  recording_summary <- presence |> as_tibble() |>
    left_join(fps_tbl, by = "recording_id") |>
    mutate(nf = coalesce(n_position, 0L)) |>
    group_by(recording_id) |>
    summarise(n_tracks = n(), n_tracks_empty = sum(is.na(n_position)),
              n_tracks_lt_1s = sum(nf < first(fps)), n_tracks_ge_60s = sum(nf >= first(fps) * 60),
              median_track_frames = median(coalesce(n_position, 0L)), max_track_frames = max(coalesce(n_position, 0L)),
              total_track_frames = sum(coalesce(n_position, 0L)), n_inconsistent_presence = sum(!coalesce(consistent, TRUE)),
              .groups = "drop") |>
    left_join(rec_frames, by = "recording_id") |>
    mutate(n_frames = frame_max - frame_min + 1L, mean_tracks_per_frame = total_track_frames / n_frames) |>
    right_join(recs |> select(recording_id, genotype, data_status), by = "recording_id") |>
    arrange(recording_id)

  # ---- write -------------------------------------------------------------------------------------------
  save_cache(midline, 1, "midline_raw.rds")
  save_cache(bend_multi, 1, "bend_multi_raw.rds")
  save_cache(curvature, 1, "curvature_raw.rds")
  save_cache(summary_wm, 1, "summary_wormlab.rds")
  RAW_FRAMES <<- frames
  save_cache(list(inventory = inventory, presence = presence, recording_summary = recording_summary), 1, "ingest_checks.rds")
  stopifnot(!anyDuplicated(frames, by = c("recording_id", "track", "frame")))
  log_msg("1C done: ", nrow(frames), " track-frames, ", nrow(presence), " raw tracks, ",
          sum(!presence$consistent, na.rm = TRUE), " tracks with source-presence mismatches")
})

# ==== D. RAW TRACK QC ===============================================================================================
local({

  log_msg("1D raw track QC")
  recs <- read_rds_out(1, "recordings.rds")
  frames <- RAW_FRAMES   # from part C
  frames <- merge(frames, as.data.table(recs)[, .(recording_id, fps)], by = "recording_id")
  n_frames_tbl <- frames[, .(n_frames_recording = max(frame)), by = recording_id]

  geom <- ring_geometry(frames, recs)
  frames <- add_frame_qc(frames, "track", geom)
  track_qc <- unit_qc(frames, "track", n_frames_tbl)
  track_qc <- merge(track_qc, as.data.table(recs)[, .(recording_id, genotype)], by = "recording_id")

  frame_flags <- frames[, .(n_track_frames = .N, frac_jump = mean(flag_jump), frac_size_outlier = mean(flag_size_outlier),
                            frac_low_fit = mean(flag_low_fit), frac_near_edge = mean(flag_near_edge, na.rm = TRUE),
                            max_tracks_same_frame = max(tabulate(frame))), by = recording_id]

  save_cache(as.data.table(geom), 1, "ring_geometry.rds")
  save_cache(list(track_qc = track_qc, frame_flags = frame_flags), 1, "raw_track_qc.rds")
  save_cache(frames, 1, "frames_raw_qc.rds")

  log_msg("1D done: ", nrow(track_qc), " raw tracks; ", sum(track_qc$flag_debris_candidate), " debris candidates; ",
          sum(track_qc$flag_jumpy), " with jumps; ", sum(track_qc$flag_full_length), " full-length")
})


# ==== E. INGEST REPORT ==================================================================================================
local({
  files <- read_rds_out(1, "filename_validation.rds")
  ring_checks <- read_rds_out(1, "filename_ring_checks.rds")
  fx <- read_rds_out(1, "filename_extra.rds")
  recs <- as.data.table(read_rds_out(1, "recordings.rds"))
  issues <- read_rds_out(1, "metadata_issues.rds")
  wpr <- read_rds_out(1, "wpr_settings.rds")
  chk <- read_rds_out(1, "ingest_checks.rds")
  rq <- read_rds_out(1, "raw_track_qc.rds")
  fmt_tbl <- function(df) { df <- as.data.frame(df)
    c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(df))),
      apply(df, 1, function(r) paste0("| ", paste(ifelse(is.na(r), "-", trimws(r)), collapse = " | "), " |"))) }

  # one line per file-name problem (from the rename table), plus problems inside files that renaming cannot fix
  fmap <- unique(as.data.table(files)[, .(folder = file.path(CFG$paths$data_dir, folder), recording_id)])
  rn <- merge(as.data.table(fx$rename), fmap, by = "folder", all.x = TRUE)
  rn[is.na(recording_id), recording_id := canon_id(current_name)]
  rn_long <- rn[, .(problem = trimws(unlist(strsplit(problem, ";")))), by = .(recording_id, current_name)]
  iss_sum <- rn_long[, .(files = .N, recordings = paste(sort(unique(na.omit(recording_id))), collapse = ", ")), by = .(issue = problem)][order(-files)]
  inner <- as.data.table(files)[!ignored & grepl("sequence_name", issues), .(issue = trimws(unlist(strsplit(issues, ";")))), by = .(recording_id, file_name)]
  inner <- inner[grepl("^sequence_name", issue)][, issue := sub(" \\(.*$", "", issue)]
  plain <- c(sequence_name_double_underscore = "video name inside the file has a double underscore (`ROUND03__RING`)",
             sequence_name_mixed_case = "video name inside the file in mixed case (`Day01_Round01`)",
             sequence_name_nonstandard = "video name inside the file in a non-standard form", sequence_name_mismatch = "video name inside the file names a different recording")
  inside <- inner[, .(files = uniqueN(file_name), recordings = paste(sort(unique(recording_id)), collapse = ", ")), by = issue][, issue := fifelse(issue %in% names(plain), plain[issue], issue)]
  # content problems per ring (naming-style items are already covered by the rename table)
  ring_iss <- as.data.table(ring_checks)[status == "present", .(item = trimws(unlist(strsplit(ring_issues, ";")))), by = recording_id]
  ring_iss <- ring_iss[nzchar(item) & !grepl("^(mixed_prefix_within_export_batch|export_batches_use_different_prefixes|multiple_sequence_names)", item)]
  ring_iss <- ring_iss[, .(ring_issues = paste(item, collapse = "; ")), by = recording_id]

  # raw tracks per recording
  tq <- as.data.table(rq$track_qc)
  raw_tab <- tq[, .(raw_tracks = .N, debris_like = sum(flag_debris_candidate), longer_than_60s = sum(duration_s >= 60),
                    longest_s = round(max(duration_s))), by = recording_id]
  raw_tab <- merge(raw_tab, as.data.table(rq$frame_flags)[, .(recording_id, pct_frames_jump = round(100 * frac_jump, 2),
                                                               pct_frames_near_edge = round(100 * frac_near_edge, 1))], by = "recording_id")
  presence_ok <- all(coalesce(chk$presence$consistent, TRUE))
  vary <- as.data.table(wpr$varying)
  key_settings <- c("thresholdLevel", "minArea", "maxArea", "minLength", "maxLength", "minWidth", "maxWidth", "UseLengthFitting", "useIlluminationModel")

  md <- c(
    "# Step 1 - Ingest report", "",
    sprintf("Generated %s by `scripts/1_ingest.R`.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
    "## Data",
    sprintf("- %d of %d recordings have exported data; missing: %s.", sum(recs$data_status == "present"), nrow(recs),
            paste(recs[data_status == "missing", recording_id], collapse = ", ")),
    { dv <- as.data.table(fx$data_versions)[recording_id %in% recs[data_status == "present", recording_id]]
      if (any(dv$data_version == "repaired"))
        sprintf("- **%d of %d recordings use the hand-repaired re-export** (`repair` in the file or folder name): %s. Their original exports are ignored. Still original: %s.",
                sum(dv$data_version == "repaired"), nrow(dv), paste(dv[data_version == "repaired", recording_id], collapse = ", "),
                if (any(dv$data_version == "original")) paste(dv[data_version == "original", recording_id], collapse = ", ") else "none")
      else "- All recordings use the original WormLab exports (no hand-repaired re-export with a `repair` suffix found yet)." },
    sprintf("- %d data files read (%d per-ring metrics + 3 per-track files per worm track). %s",
            sum(!files$ignored & files$parsed), length(PER_RING_METRICS),
            if (presence_ok) "All metric files agree on which frames each track is present in." else "WARNING: metric files disagree on frame presence for some tracks."),
    { rp <- recs[data_status == "present"]; nf <- as.data.table(chk$recording_summary)[!is.na(n_frames), n_frames]
      rng <- function(x, d = 0) { x <- round(range(x, na.rm = TRUE), d); if (x[1] == x[2]) format(x[1]) else paste(x, collapse = "-") }
      sprintf("- %s fps, %s frames (%s s) per recording. Pixel size from each WormLab project: %s um/px. %s",
              rng(rp$fps, 2), rng(nf), rng(nf / median(rp$fps, na.rm = TRUE)), rng(rp$scale_um_per_px, 2),
              if (all(is.na(rp$scale_conditions))) "The conditions sheet gives no scale, so it was not cross-checked."
              else if (all(coalesce(rp$scale_matches_conditions, TRUE))) "Where the conditions sheet gives a scale, it matches."
              else "It differs from the conditions-sheet scale for some recordings (see Metadata).") }, "",
    "## File names",
    sprintf("**%d files have non-standard names; `rename_files.csv` lists each one with a suggested name.** Renaming is optional: the pipeline reads both forms and never renames raw data.",
            nrow(fx$rename)), "",
    sprintf("Standard form: `%s_<Metric>[Track_<n>].csv`. Files are matched on the metric name (and track number) only: WormLab adds `.csv_` after the prefix in some exports (`%s.csv_Speed.csv`) and not in others, and either form is accepted without a rename. Videos and projects: `DAYdd_ROUNDdd_RINGdd_...` with single underscores (3-digit rounds such as `ROUND010` are accepted).",
            CANON_PREFIX, CANON_PREFIX), "",
    fmt_tbl(iss_sum[, .(problem = issue, files, recordings)]), "",
    if (nrow(inside)) c("Names stored *inside* the exported files cannot be fixed by renaming (they come from the video name used in WormLab):",
                        paste0("- ", inside$issue, ": ", inside$files, " files (", inside$recordings, ")"), "") else NULL,
    if (nrow(ring_iss)) c("Content problems found per ring:", paste0("- ", ring_iss$recording_id, ": ", ring_iss$ring_issues), "") else
      "Content checks passed for every ring (all metrics present; track counts agree across files and with WormLab's Track Summary).",
    "",
    "## Metadata",
    { rp <- recs[!is.na(samplesheet_date)]
      sprintf("- Samplesheet `Date` matches the imaging (video) date for %d of %d recordings and the L4 plating date for %d.",
              sum(rp$samplesheet_date_matches_video, na.rm = TRUE), nrow(rp), sum(rp$samplesheet_date_matches_plating, na.rm = TRUE)) },
    paste0("- ", with(issues |> filter(!is.na(recording_id), !grepl("^samplesheet Date", issue)), paste0(recording_id, ": ", issue))),
    sprintf("- WormLab detection settings differ between the %d projects (range across projects; size limits in pixels; 10000 / 0 = limit switched off): %s.",
            sum(recs$data_status == "present"),
            paste(vary[setting %in% key_settings, {
              v <- suppressWarnings(as.numeric(strsplit(values, " / ")[[1]]))
              sprintf("%s %s-%s", setting, signif(min(v), 3), signif(max(v), 3))
            }, by = setting]$V1, collapse = "; ")), "",
    "## Raw WormLab tracks (before repair)",
    "Debris-like = shorter than 1 s and moving < 100 um. Jump = centroid moving > 1000 um/s between two frames.", "",
    fmt_tbl(raw_tab), "")
  writeLines(md, out_path(1, "INGEST_REPORT.md"))
  log_msg("1E done: report written")
})
