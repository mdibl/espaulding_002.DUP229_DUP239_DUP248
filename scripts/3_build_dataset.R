# 3 - BUILD DATASET: analysis-ready tables from the repaired tracks.
#
# Inputs : output/_cache/1_ingest/ (recordings, midlines, posture) and output/_cache/2_track_repair/ (repaired frames,
#          fragment mapping, contacts, review events)
# Outputs: output/3_build_dataset/
#   DATASET_REPORT.md         one page: status per recording, what the numbers mean, contact summary, next steps
#   worms_frames.csv.gz       one row per worm per frame: position, speed, behaviour, body size, link confidence,
#                             per-frame QC. Use rows with worm_qc_pass & frame_qc_ok.
#   worms_summary.csv         one row per worm: duration, coverage, speed, reversals, size, swimming metrics (activity,
#                             wave initiation rate, stretch, asymmetry, self-contact), contact, QC pass / reason
#   recordings_summary.csv    one row per recording: plate, ring, strain, worms found vs 5, contact / clumping, review items
#   contacts.csv              one row per touch / crossing / clump bout, with video time and pixel position
#   posture_frames.csv.gz     17-point midline, bending angles and curvature per worm per frame
#   plots/                    worm_counts.png, clumping_over_time.png
#
# Parts:
#   A. Worm summary   per-worm duration, coverage, behaviour, size, QC pass/fail (+ contact from step 2)
#   B. Frame table    per-frame table for every worm, explicit rows for frames inside link gaps
#   C. Posture        midline / bending angle / curvature in one table
#   D. Recordings     counts vs the known 5 worms per ring, contact and clumping, review items, report, plots

source(file.path(Sys.getenv("WORMLAB_ROOT", "."), "scripts", "R", "utils_ids.R"))
source(proj_path("scripts", "R", "utils_qc.R"))
source(proj_path("scripts", "R", "utils_plot.R"))

log_msg("3 build dataset")
q <- CFG$qc
n_expected <- CFG$design$worms_per_ring
recs <- as.data.table(read_rds_out(1, "recordings.rds"))
recs[, plate := round]
fr <- read_rds_out(2, "frames_repaired.rds")
mapping <- read_rds_out(2, "segment_mapping.rds")
worm_contact <- read_rds_out(2, "worm_contact.rds")
st <- read_rds_out(2, "frame_status.rds")
contacts <- read_rds_out(2, "contacts.rds")
queue <- read_rds_out(2, "review_events.rds")
n_frames_tbl <- fr[, .(n_frames_recording = max(frame)), by = recording_id]
id_cols <- c("recording_id", "genotype", "plate", "ring", "day")

# ==== A. WORM SUMMARY ===================================================================================================
wf <- fr[seg_class == "worm"]
ws <- unit_qc(wf, "worm_id", n_frames_tbl)
beh <- wf[, {
  rev_on <- reversal & !shift(reversal, fill = FALSE)
  .(n_reversals = sum(rev_on, na.rm = TRUE), reversals_per_min = sum(rev_on, na.rm = TRUE) / (.N / fps[1] / 60),
    frac_idle = mean(mobility == "idle", na.rm = TRUE),
    mean_abs_smoothed_speed_um_s = mean(abs(smoothed_speed_um_s), na.rm = TRUE), n_omega_frames = sum(omega_bend, na.rm = TRUE),
    mean_width_um = mean(width_um, na.rm = TRUE), mean_length_um = mean(length_um, na.rm = TRUE),
    mean_area_um2 = mean(area_um2, na.rm = TRUE), mean_wavelength_um = mean(wavelength_um, na.rm = TRUE),
    # WormLab center-point speed is signed (negative = moving tail-first by WormLab's head/tail call)
    mean_center_point_speed_um_s = mean(speed_um_s, na.rm = TRUE),
    # WormLab swimming metrics (NA if not exported)
    mean_activity = mean(activity, na.rm = TRUE), mean_wave_init_per_min = mean(wave_init_per_min, na.rm = TRUE),
    mean_stretch_per_mm = mean(stretch_per_mm, na.rm = TRUE), mean_asymmetry_per_mm = mean(asymmetry_per_mm, na.rm = TRUE),
    mean_self_contact_mm = mean(self_contact_mm, na.rm = TRUE),
    orig_tracks = paste(sort(unique(track)), collapse = ","))
}, by = .(recording_id, worm_id)]
seg_info <- mapping[seg_class == "worm", .(n_fragments = .N, weakest_link_confidence = worm_min_confidence[1],
                                           any_small_object = any(flag_small_object), any_stationary = any(flag_stationary)),
                    by = .(recording_id, worm_id)]
worms <- Reduce(function(a, b) merge(a, b, by = c("recording_id", "worm_id"), all = TRUE), list(ws, beh, seg_info))
worms <- merge(worms, worm_contact, by = c("recording_id", "worm_id"), all.x = TRUE)
worms[, qc_fail_reason := sub(";$", "", paste0(
  fifelse(n_frames < q$worm_min_frames, sprintf("present < %d frames;", q$worm_min_frames), ""),
  fifelse(coverage < q$worm_min_coverage, sprintf("coverage < %.2f;", q$worm_min_coverage), ""),
  fifelse(any_small_object, "small object (debris or mis-detection);", "")))]
worms[, qc_pass := qc_fail_reason == ""]
worms <- merge(recs[, ..id_cols], worms, by = "recording_id")
setcolorder(worms, c(id_cols, "worm_id", "qc_pass", "qc_fail_reason"))

# ==== B. FRAME TABLE ====================================================================================================
gap_rows <- merge(mapping[!is.na(link_from), .(recording_id, worm_id, segment_id, link_from, start)],
                  mapping[, .(recording_id, link_from = segment_id, prev_end = end)], by = c("recording_id", "link_from"))
gap_rows <- gap_rows[start - prev_end > 1, .(frame = seq(prev_end + 1L, start - 1L)), by = .(recording_id, worm_id, segment_id)]
gap_rows[, `:=`(seg_class = "worm", in_link_gap = TRUE, has_position = FALSE)]
metric_cols <- c("x_um", "y_um", "area_um2", "length_um", "width_um", "wavelength_um", "fit", "bend_mid_deg",
                 "direction_deg", "speed_um_s", "smoothed_speed_um_s", "mavg_speed_um_s", "mobility", "reversal", "omega_bend", "pirouette",
                 "activity", "wave_init_per_min", "stretch_per_mm", "asymmetry_per_mm", "self_contact_mm")
flag_cols <- c("step_um", "step_speed_um_s", "flag_jump", "flag_size_outlier", "flag_low_fit", "dist_fov_edge_um", "flag_near_edge")
master <- rbind(fr[, c("recording_id", "worm_id", "track", "segment_id", "seg_class", "frame", "has_position", metric_cols, flag_cols),
                   with = FALSE][, in_link_gap := FALSE], gap_rows, fill = TRUE)
setnames(master, "track", "orig_track")
master <- merge(master, recs[, c(id_cols, "fps"), with = FALSE], by = "recording_id")
master[, time_s := (frame - 1L) / fps][, fps := NULL]
master <- merge(master, worms[, .(worm_id, worm_qc_pass = qc_pass)], by = "worm_id", all.x = TRUE)
master[is.na(worm_id), worm_qc_pass := FALSE]
master <- merge(master, mapping[, .(recording_id, segment_id, link_confidence_in = round(confidence, 3))], by = c("recording_id", "segment_id"), all.x = TRUE)
setcolorder(master, c(id_cols, "worm_id", "worm_qc_pass", "orig_track", "segment_id", "seg_class", "frame", "time_s", "in_link_gap", "has_position"))
setorder(master, recording_id, worm_id, frame, orig_track, na.last = TRUE)
stopifnot(!anyDuplicated(master[!is.na(worm_id)], by = c("worm_id", "frame")))
worms_frames <- master[!is.na(worm_id)]
worms_frames[, frame_qc_ok := !(coalesce(flag_jump, FALSE) | coalesce(flag_size_outlier, FALSE) | coalesce(flag_low_fit, FALSE)) & !in_link_gap]
worms_frames <- worms_frames[, c(id_cols, "worm_id", "worm_qc_pass", "orig_track", "frame", "time_s", "in_link_gap", "frame_qc_ok",
                                 "link_confidence_in", "flag_near_edge", "x_um", "y_um", "speed_um_s", "smoothed_speed_um_s", "direction_deg",
                                 "mobility", "reversal", "omega_bend", "pirouette", "length_um", "width_um", "area_um2", "wavelength_um",
                                 "bend_mid_deg", "fit", "activity", "wave_init_per_min", "stretch_per_mm", "asymmetry_per_mm",
                                 "self_contact_mm"), with = FALSE]
setnames(worms_frames, "flag_near_edge", "near_edge")

# ==== C. POSTURE ========================================================================================================
keys <- fr[seg_class == "worm", .(recording_id, track, frame, worm_id)]
join_keys <- function(x, prefix = NULL) {
  x <- merge(keys, x, by = c("recording_id", "track", "frame"))
  setnames(x, "track", "orig_track")
  pc <- grep("^p[0-9]+$", names(x), value = TRUE)
  if (!is.null(prefix)) setnames(x, pc, paste0(prefix, pc))
  x
}
midline <- join_keys(read_rds_out(1, "midline_raw.rds"))
bend <- join_keys(read_rds_out(1, "bend_multi_raw.rds"), "bend_")
curv <- read_rds_out(1, "curvature_raw.rds")
setnames(curv, grep("^p[0-9]+$", names(curv), value = TRUE), paste0("curv_", grep("^p[0-9]+$", names(curv), value = TRUE)))
setnames(curv, "track", "orig_track")
posture <- merge(merge(midline, bend, by = c("recording_id", "orig_track", "frame", "worm_id")), curv, by = c("recording_id", "orig_track", "frame"))
setcolorder(posture, c("recording_id", "worm_id", "orig_track", "frame"))

# ==== D. RECORDINGS =====================================================================================================
pass_ids <- worms[qc_pass == TRUE, worm_id]
st_rec <- st[, .(pct_time_all_tracked = round(100 * mean(n_tracked >= n_expected)), pct_worm_time_clumped = round(100 * mean(n_clumped) / n_expected, 1),
                 pct_worm_time_touching = round(100 * mean(n_touching) / n_expected, 1),
                 pct_worm_time_not_visible = round(100 * mean(n_not_visible) / n_expected, 1)), by = recording_id]
ct <- contacts[, .(n_touch_bouts = sum(type %in% c("touch", "cross")), n_crossings = sum(type == "cross"), n_clumps = sum(type == "clump")), by = recording_id]
rq <- queue[, .(review_items = .N,
                lowest_confidence = suppressWarnings(min(confidence, na.rm = TRUE))), by = recording_id][!is.finite(lowest_confidence), lowest_confidence := NA]
counts <- mapping[, .(raw_tracks = uniqueN(orig_track), worms_identified = uniqueN(worm_id, na.rm = TRUE),
                      worms_qc_pass = uniqueN(worm_id[worm_id %in% pass_ids], na.rm = TRUE)), by = recording_id]
key <- Reduce(function(a, b) merge(a, b, by = "recording_id", all.x = TRUE), list(
  recs[, .(recording_id, plate, ring, genotype, day, data_status, video_file, video_datetime, scale_um_per_px, fps, temperature_c,
           acclimation_min, minutes_in_ring_before_video = round(minutes_in_ring_before_video, 1), notes)],
  counts, st_rec, ct, rq))
key[, expected_worms := fifelse(data_status == "present", n_expected, NA_integer_)]
key[, status := {
  r <- character(0)
  if (data_status == "missing") r <- "NO DATA" else {
    if (worms_qc_pass != expected_worms) r <- c(r, sprintf("%d identities for %d worms", worms_qc_pass, expected_worms))
    if (pct_time_all_tracked < q$min_pct_time_all_tracked) r <- c(r, sprintf("all %d tracked only %d%% of the time", expected_worms, pct_time_all_tracked))
  }
  if (!length(r)) "OK" else if (r[1] == "NO DATA") r else paste("CHECK:", paste(r, collapse = "; "))
}, by = recording_id]
setcolorder(key, c("recording_id", "plate", "ring", "genotype", "status", "worms_qc_pass", "expected_worms", "pct_time_all_tracked",
                   "pct_worm_time_touching", "pct_worm_time_clumped", "review_items", "lowest_confidence"))
setorder(key, plate, ring)

# ---- write --------------------------------------------------------------------------------------------------------------
write_table(worms_frames, 3, "worms_frames.csv.gz", rds = TRUE)
write_table(worms[, .(recording_id, genotype, plate, ring, day, worm_id, qc_pass, qc_fail_reason,
                      first_s = round((first_frame - 1) / fps, 2), last_s = round((last_frame - 1) / fps, 2), duration_s = round(duration_s, 2),
                      coverage = round(coverage, 3), n_fragments, weakest_link_confidence = round(weakest_link_confidence, 3), orig_tracks,
                      median_speed_um_s = round(median_speed_um_s, 1), mean_abs_smoothed_speed_um_s = round(mean_abs_smoothed_speed_um_s, 1),
                      frac_idle = round(frac_idle, 3), n_reversals, reversals_per_min = round(reversals_per_min, 2), n_omega_frames,
                      mean_length_um = round(mean_length_um, 1), mean_width_um = round(mean_width_um, 1), mean_area_um2 = round(mean_area_um2),
                      mean_center_point_speed_um_s = round(mean_center_point_speed_um_s, 2), mean_activity = round(mean_activity, 3),
                      mean_wave_init_per_min = round(mean_wave_init_per_min, 3), mean_stretch_per_mm = round(mean_stretch_per_mm, 3),
                      mean_asymmetry_per_mm = round(mean_asymmetry_per_mm, 4), mean_self_contact_mm = round(mean_self_contact_mm, 4),
                      frac_near_edge = round(frac_near_edge, 3), contact_time_s, frac_time_in_contact, n_contact_bouts, n_crossings, clumped_time_s)],
            3, "worms_summary.csv", rds = TRUE)
write_table(key, 3, "recordings_summary.csv", rds = TRUE)
write_table(posture, 3, "posture_frames.csv.gz")
write_table(contacts, 3, "contacts.csv")
# ---- plots ------------------------------------------------------------------------------------------------------------
cl <- melt(key[data_status == "present"], id.vars = c("recording_id", "genotype", "plate", "ring"),
           measure.vars = c("raw_tracks", "worms_identified", "worms_qc_pass"), variable.name = "stage", value.name = "n")
stage_lab <- c(raw_tracks = "Raw WormLab tracks", worms_identified = "Worm identities after repair", worms_qc_pass = "Worm identities passing QC")
cl[, stage := factor(stage_lab[as.character(stage)], levels = stage_lab)]
cl[, rec_lab := sprintf("P%d·R%d\n%s", plate, ring, genotype)]
p <- ggplot(cl, aes(rec_lab, n, fill = stage)) +
  geom_hline(yintercept = n_expected, colour = INK, linetype = "22", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8, colour = SURFACE, linewidth = 0.4) +
  geom_text(aes(label = n), position = position_dodge(width = 0.85), vjust = -0.4, size = 3, colour = INK_2) +
  scale_fill_manual(values = setNames(PAL_CAT[1:3], stage_lab)) +
  scale_y_continuous(trans = "sqrt", breaks = c(0, 5, 10, 20, 40, 70), expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Worm counts per recording", subtitle = sprintf("Dashed line = %d worms per ring. P = plate (round), R = ring. Square-root y axis.", n_expected),
       x = NULL, y = "Count", fill = NULL) +
  theme_qc(11) + theme(axis.text.x = element_text(size = 8))
save_plot(p, 3, "plots", "worm_counts.png", width = 14, height = 6.5)

lv <- c(n_alone = "Alone", n_touching = "Touching", n_clumped = "In a clump", n_not_visible = "Not visible")
pl <- melt(st[frame %% 7 == 1], id.vars = c("recording_id", "frame"), measure.vars = names(lv), variable.name = "state", value.name = "n")
pl[, state := factor(lv[as.character(state)], levels = rev(lv))]
pl <- merge(pl, recs[, .(recording_id, genotype, plate, ring, fps)], by = "recording_id")
pl[, `:=`(t = (frame - 1) / fps, panel = sprintf("P%d·R%d  %s", plate, ring, genotype))]
p2 <- ggplot(pl, aes(t, n, fill = state)) +
  geom_area(position = "stack", colour = NA) + facet_wrap(~panel, ncol = 3) +
  scale_fill_manual(values = c(Alone = PAL_CAT[1], Touching = PAL_CAT[4], `In a clump` = PAL_CAT[2], `Not visible` = GRID), breaks = unname(lv)) +
  scale_x_continuous(breaks = seq(0, 300, 60), expand = c(0, 0)) + scale_y_continuous(breaks = 0:n_expected, expand = c(0, 0)) +
  labs(title = "What the worms are doing over time", x = "Time in video (s)", y = "Worms", fill = NULL) +
  theme_qc(10) + theme(strip.text = element_text(size = 8.5), panel.spacing = unit(10, "pt"))
save_plot(p2, 3, "plots", "clumping_over_time.png", width = 14, height = 11)

# ---- one-page report ---------------------------------------------------------------------------------------------------
fmt_tbl <- function(df) { df <- as.data.frame(df)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(df))),
    apply(df, 1, function(r) paste0("| ", paste(ifelse(is.na(r), "-", trimws(r)), collapse = " | "), " |"))) }
fps_med <- median(recs$fps, na.rm = TRUE)
cs <- contacts[, .(bouts = .N, total_s = round(sum(duration_s))), by = type]
md <- c(
  "# Step 3 - Dataset report", "",
  sprintf("Generated %s by `scripts/3_build_dataset.R`. %d of %d recordings have data; every ring holds %d worms. P = plate (= round), R = ring.",
          format(Sys.time(), "%Y-%m-%d %H:%M"), sum(key$data_status == "present"), nrow(key), n_expected), "",
  "## Status per recording",
  fmt_tbl(key[, .(recording = recording_id, P = plate, R = ring, strain = genotype, `worms (QC pass)` = worms_qc_pass,
                  `% time all 5 tracked` = pct_time_all_tracked, `% worm-time touching` = pct_worm_time_touching,
                  `% worm-time clumped` = pct_worm_time_clumped, `review items` = review_items,
                  `lowest confidence` = round(lowest_confidence, 2), status)]), "",
  "## What the numbers mean",
  sprintf("- **More than %d identities** = one worm's track was split into several IDs (usually after a long clump or absence) and could not be re-joined with confidence. They are not extra worms; step 4 weights each identity by its tracked time so a split worm is not counted twice.", n_expected),
  sprintf("- **%% time all %d tracked** = how often every worm is individually visible. The rest of the time some are clumped or out of frame: their data are missing, not wrong.", n_expected),
  "- **Frame QC**: `frame_qc_ok` is FALSE for centroid jumps, size outliers and poor WormLab fit; `link_confidence_in` is the confidence of the link that joined that fragment to the worm (empty = start of the worm).",
  "",
  "## Worm QC: what \"pass QC\" means",
  sprintf("%d of %d worm identities pass QC. An identity passes only if it meets all three rules below. Only identities that pass are used in step 4.", sum(worms$qc_pass), nrow(worms)), "",
  "| rule | threshold (`scripts/config.yml`) | why |", "|---|---|---|",
  sprintf("| present long enough | at least %d frames (%.0f s), `qc.worm_min_frames` | shorter pieces give unreliable rates such as reversals per minute |", q$worm_min_frames, q$worm_min_frames / fps_med),
  sprintf("| coverage | tracked in at least %.0f%% of the frames between its first and last appearance, `qc.worm_min_coverage` | excludes identities that are mostly gaps |", 100 * q$worm_min_coverage),
  sprintf("| normal size | median area at least %.0f%% of a typical worm's, `repair.small_area_ratio` | smaller objects are likely debris or a partial detection |", 100 * CFG$repair$small_area_ratio), "",
  { f <- worms[qc_pass == FALSE]
    lines <- function(sel, what) { g <- f[sel]; if (!nrow(g)) return(character(0))
      by_rec <- g[, .N, by = recording_id][order(recording_id)]
      sprintf("- **%d %s**: %s.", nrow(g), what, paste(sprintf("%s (%d)", by_rec$recording_id, by_rec$N), collapse = ", ")) }
    c(if (nrow(f)) "Identities that fail:" else "No identity fails QC.",
      lines(f$any_small_object, "too small (these are the `small_object` items in the review queue)"),
      lines(!f$any_small_object & f$n_frames < q$worm_min_frames, sprintf("present for less than %.0f s (short fragments that could not be confidently joined to a longer worm)", q$worm_min_frames / fps_med)),
      lines(!f$any_small_object & f$n_frames >= q$worm_min_frames & f$coverage < q$worm_min_coverage, "with coverage below the threshold")) },
  "",
  sprintf("**What passing does not mean:** that an identity is a complete, correctly repaired worm. The %d passing identities still cover only %d real worms, because some worms are split into several identities. Step 4 weights each identity by its tracked time, so a split worm is not counted twice. Passing also says nothing about whether a link is right; that is what the review queue is for.",
          sum(worms$qc_pass), n_expected * sum(key$data_status == "present")), "",
  "Each identity's result is in `worms_summary.csv` (`qc_pass`, `qc_fail_reason`); `worm_qc_pass` in `worms_frames.csv.gz` marks the same identities.", "",
  "## Contact and clumping (`contacts.csv`)",
  sprintf("- Touching = two worms' midlines within %d um (about one body width); crossing = the midlines intersect; clump = WormLab saw 2+ worms as one object.", CFG$contact$touch_um),
  paste0("- ", cs$type, ": ", cs$bouts, " bouts, ", cs$total_s, " s in total"),
  sprintf("- `clumping_over_time.png` shows, per recording, how many of the %d worms are alone, touching, clumped or not visible at each moment.", n_expected), "",
  "## Next steps",
  "1. Repair the tracks in WormLab using `2_track_repair/review_queue.csv` as the work list (recording by recording, worm by worm), add direction, re-export all data with the `repair` suffix, and rerun `Rscript scripts/run_all.R`.",
  "2. Recordings with status CHECK have fewer usable worm-minutes; consider whether they should be weighted or excluded in downstream analysis.",
  "3. Strain comparison: `4_genotype_compare/GENOTYPE_REPORT.md`.", "")
writeLines(md, out_path(3, "DATASET_REPORT.md"))
log_msg("3 done: ", nrow(worms_frames), " worm-frame rows; ", nrow(worms), " worms (", sum(worms$qc_pass), " pass QC)")
