# Per-frame and per-unit QC metrics. A "unit" is a raw track (04, pre-repair) or a repaired worm (07, post-repair).
# All thresholds come from CFG$qc.

# ---- arena geometry ------------------------------------------------------------------------------
# Worms reach the borders of the camera field of view (FOV), so the FOV edge is the hard boundary where tracks
# are lost; "near edge" is defined against the FOV. A ring circle is also fitted (Kasa least squares on the
# convex hull of all centroids) and reported, but only for information: where worms occupy part of the ring
# the fitted circle is too small, so it is not used for flags.
fit_circle <- function(x, y) {
  A <- cbind(x, y, 1)
  b <- x^2 + y^2
  p <- qr.solve(A, b)
  cx <- p[1] / 2; cy <- p[2] / 2
  list(cx = cx, cy = cy, r = sqrt(p[3] + cx^2 + cy^2))
}

ring_geometry <- function(frames, recs) {
  g <- as.data.table(recs)[data_status == "present",
                           .(recording_id, fov_w_um = frame_width_px * scale_um_per_px,
                             fov_h_um = frame_height_px * scale_um_per_px)]
  circ <- frames[has_position == TRUE, {
    h <- chull(x_um, y_um)
    cf <- fit_circle(x_um[h], y_um[h])
    d <- sqrt((x_um - cf$cx)^2 + (y_um - cf$cy)^2)
    .(ring_cx_um = cf$cx, ring_cy_um = cf$cy, ring_r_fit_um = cf$r,
      ring_r_um = unname(quantile(d, CFG$qc$ring_radius_quantile)),
      x_min_um = min(x_um), x_max_um = max(x_um), y_min_um = min(y_um), y_max_um = max(y_um))
  }, by = recording_id]
  g <- merge(g, circ, by = "recording_id", all.x = TRUE)
  g[, ring_inside_fov := ring_cx_um - ring_r_um > 0 & ring_cx_um + ring_r_um < fov_w_um &
                          ring_cy_um - ring_r_um > 0 & ring_cy_um + ring_r_um < fov_h_um]
  g[]
}

# ---- per-frame flags -------------------------------------------------------------------------------
# dt: recording_id, <unit>, frame, x_um, y_um, length_um, area_um2, fit (+ others); fps column required.
add_frame_qc <- function(dt, unit, geom) {
  q <- CFG$qc
  dt <- merge(dt, geom[, .(recording_id, fov_w_um, fov_h_um, ring_cx_um, ring_cy_um, ring_r_um, ring_inside_fov)],
              by = "recording_id", all.x = TRUE)
  setorderv(dt, c("recording_id", unit, "frame"))
  dt[, `:=`(dframe = frame - shift(frame), step_um = sqrt((x_um - shift(x_um))^2 + (y_um - shift(y_um))^2)),
     by = c("recording_id", unit)]
  dt[, step_speed_um_s := step_um / (dframe / fps)]
  dt[, flag_jump := !is.na(step_speed_um_s) & step_speed_um_s > q$max_speed_um_s]
  mad_flag <- function(v) {
    med <- median(v, na.rm = TRUE); s <- mad(v, na.rm = TRUE)
    !is.na(v) & s > 0 & abs(v - med) > q$size_mad_k * s
  }
  dt[, flag_size_outlier := mad_flag(length_um) | mad_flag(area_um2), by = c("recording_id", unit)]
  dt[, flag_low_fit := !is.na(fit) & fit < q$fit_min]
  dt[, dist_fov_edge_um := pmin(x_um, fov_w_um - x_um, y_um, fov_h_um - y_um)]
  dt[, dist_ring_edge_um := ring_r_um - sqrt((x_um - ring_cx_um)^2 + (y_um - ring_cy_um)^2)]
  dt[, flag_near_edge := dist_fov_edge_um < q$edge_margin_um]
  dt[, c("fov_w_um", "fov_h_um", "ring_cx_um", "ring_cy_um", "ring_r_um", "ring_inside_fov") := NULL]
  dt[]
}

longest_run <- function(v) {
  v <- v[!is.na(v)]
  if (!length(v)) return(0L)
  max(rle(v)$lengths)
}

# ---- per-unit summary -------------------------------------------------------------------------------------
unit_qc <- function(dt, unit, n_frames_tbl) {
  q <- CFG$qc
  s <- dt[, {
    fr <- frame
    gaps <- diff(fr) - 1L
    .(first_frame = min(fr), last_frame = max(fr), n_frames = .N,
      span_frames = max(fr) - min(fr) + 1L,
      n_internal_gaps = sum(gaps > 0), max_gap_frames = if (length(gaps)) max(gaps) else 0L,
      net_disp_um = sqrt((x_um[.N] - x_um[1])^2 + (y_um[.N] - y_um[1])^2),
      path_um = sum(step_um[!flag_jump], na.rm = TRUE),
      median_speed_um_s = median(step_speed_um_s, na.rm = TRUE),
      n_jumps = sum(flag_jump),
      max_step_speed_um_s = if (all(is.na(step_speed_um_s))) NA_real_ else max(step_speed_um_s, na.rm = TRUE),
      median_length_um = median(length_um, na.rm = TRUE), cv_length = sd(length_um, na.rm = TRUE) / mean(length_um, na.rm = TRUE),
      median_area_um2 = median(area_um2, na.rm = TRUE), cv_area = sd(area_um2, na.rm = TRUE) / mean(area_um2, na.rm = TRUE),
      median_width_um = median(width_um, na.rm = TRUE),
      frac_size_outlier = mean(flag_size_outlier), longest_flat_length_run = longest_run(length_um),
      mean_fit = mean(fit, na.rm = TRUE), frac_low_fit = mean(flag_low_fit),
      frac_near_edge = mean(flag_near_edge, na.rm = TRUE), min_dist_fov_edge_um = min(dist_fov_edge_um),
      starts_near_edge = flag_near_edge[1], ends_near_edge = flag_near_edge[.N],
      fps = fps[1])
  }, by = c("recording_id", unit)]
  s <- merge(s, n_frames_tbl, by = "recording_id", all.x = TRUE)
  s[, `:=`(duration_s = n_frames / fps, coverage = n_frames / span_frames,
           frac_of_recording = n_frames / n_frames_recording)]
  s[, `:=`(
    flag_debris_candidate = n_frames < q$debris_max_frames & path_um < q$debris_max_path_um,
    flag_size_unstable = frac_size_outlier > q$size_outlier_frac,
    flag_jumpy = n_jumps > 0,
    flag_flat_size = longest_flat_length_run >= q$flat_run_frames,
    flag_low_fit = frac_low_fit > q$low_fit_frac,
    flag_edge_heavy = frac_near_edge > q$edge_heavy_frac,
    flag_full_length = frac_of_recording >= q$full_length_frac
  )]
  s[]
}
