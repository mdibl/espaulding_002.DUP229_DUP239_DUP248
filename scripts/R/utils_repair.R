# Track repair: split raw tracks at identity breaks, classify segments, link fragments into worms.
# All thresholds come from CFG$repair (and CFG$qc for edge margin). See 05_track_repair.R for the overview.

BIG <- 1e6  # "forbidden" cost for the assignment solver (it needs finite costs)

# ---- 1. pre-split -------------------------------------------------------------------------------------
# A raw track is split where (a) one centroid step exceeds jump_min_um (identity swap / mis-detection), or
# (b) the median area over the next w frames differs from the median over the previous w frames by more than
#     size_step_frac (a second worm merged into or separated from the tracked object).
find_split_frames <- function(frame, step_um, area, rp) {
  n <- length(frame)
  cut <- which(!is.na(step_um) & step_um > rp$jump_min_um)
  w <- rp$size_step_window
  if (n >= 2 * w + 1 && sum(!is.na(area)) > 2 * w) {
    a <- zoo_fill(area)
    before <- frollapply(a, w, median, align = "right")
    after <- frollapply(a, w, median, align = "left")
    ratio <- after / shift(before, 1)          # frame k: median(k..k+w-1) / median(k-w..k-1)
    big <- which(!is.na(ratio) & abs(log(ratio)) > log1p(rp$size_step_frac))
    if (length(big)) {
      runs <- split(big, cumsum(c(1, diff(big) > 1)))
      cut <- c(cut, vapply(runs, function(r) r[which.max(abs(log(ratio[r])))], numeric(1)))
    }
  }
  cut <- sort(unique(cut[cut > 1]))
  frame[cut]
}

zoo_fill <- function(v) {  # carry last observation forward/backward so rolling medians have no NA
  if (all(is.na(v))) return(rep(0, length(v)))
  idx <- which(!is.na(v))
  v[seq_len(idx[1] - 1)] <- v[idx[1]]
  for (i in seq_along(v)) if (is.na(v[i])) v[i] <- v[i - 1]
  v
}

make_segments <- function(frames, rp) {
  frames <- copy(frames)
  setorder(frames, recording_id, track, frame)
  splits <- frames[, .(split_frame = find_split_frames(frame, step_um, area_um2, rp)), by = .(recording_id, track)]
  splits[, reason := "automatic"]
  # segment number = 1 + number of split frames at or before this frame
  frames[, seg_n := {
    sf <- splits[recording_id == .BY$recording_id & track == .BY$track, sort(split_frame)]
    1L + findInterval(frame, sf)
  }, by = .(recording_id, track)]
  frames[, segment_id := sprintf("%d.s%d", track, seg_n)]
  list(frames = frames, splits = splits)
}

# ---- 2. segment features + classes --------------------------------------------------------------------
segment_features <- function(fr, rp) {
  vw <- rp$vel_window
  s <- fr[, {
    n <- .N; k <- min(3L, n); vk <- min(vw, n)
    .(orig_track = track[1], start = frame[1], end = frame[n], n_frames = n,
      xs = mean(x_um[1:k]), ys = mean(y_um[1:k]), xe = mean(x_um[(n - k + 1):n]), ye = mean(y_um[(n - k + 1):n]),
      vxs = if (n > 1) (x_um[vk] - x_um[1]) / max(1, vk - 1) else 0, vys = if (n > 1) (y_um[vk] - y_um[1]) / max(1, vk - 1) else 0,
      vxe = if (n > 1) (x_um[n] - x_um[n - vk + 1]) / max(1, vk - 1) else 0, vye = if (n > 1) (y_um[n] - y_um[n - vk + 1]) / max(1, vk - 1) else 0,
      path_um = sum(step_um[-1], na.rm = TRUE),
      max_disp_um = max(sqrt((x_um - median(x_um))^2 + (y_um - median(y_um))^2)),
      med_length = median(length_um, na.rm = TRUE), med_area = median(area_um2, na.rm = TRUE),
      med_width = median(width_um, na.rm = TRUE),
      edge_start = dist_fov_edge_um[1], edge_end = dist_fov_edge_um[n])
  }, by = .(recording_id, segment_id)]
  s
}

classify_segments <- function(s, rp, qp) {
  # reference single-worm size per recording: frame-weighted median over non-debris segments
  wmed <- function(x, w) { o <- order(x); x <- x[o]; w <- w[o]; x[which(cumsum(w) >= sum(w) / 2)[1]] }
  s[, is_debris := (n_frames < rp$min_seg_frames & path_um < rp$min_seg_path_um) |
        is.na(med_area) | med_area < rp$area_min_um2 | med_area > rp$area_max_um2]
  ref <- s[is_debris == FALSE, .(ref_area = wmed(med_area, n_frames), ref_length = wmed(med_length, n_frames)), by = recording_id]
  s <- merge(s, ref, by = "recording_id", all.x = TRUE)
  s[, is_blob := !is_debris & (med_area > rp$blob_area_ratio * ref_area | med_length > rp$blob_length_ratio * ref_length)]
  s[, seg_class := fcase(is_debris, "debris", is_blob, "merged_blob", default = "worm")]
  s[, flag_small_object := seg_class == "worm" & med_area < rp$small_area_ratio * ref_area]
  s[, flag_stationary := seg_class == "worm" & n_frames >= qp$worm_min_frames & max_disp_um < rp$stationary_max_um]
  s[, `:=`(starts_at_edge = edge_start < qp$edge_margin_um, ends_at_edge = edge_end < qp$edge_margin_um)]
  s[, c("is_debris", "is_blob") := NULL]
  s[]
}

# ---- 3. candidate links ------------------------------------------------------------------------------------
candidate_links <- function(s, rp, fps) {
  w <- s[seg_class == "worm"]
  if (nrow(w) < 2) return(data.table())
  p <- CJ(from = w$segment_id, to = w$segment_id)[from != to]
  a <- w[, .(from = segment_id, endA = end, xe, ye, vxe, vye, LA = med_length, AA = med_area, edgeA = ends_at_edge)]
  b <- w[, .(to = segment_id, startB = start, xs, ys, vxs, vys, LB = med_length, AB = med_area, edgeB = starts_at_edge)]
  p <- merge(merge(p, a, by = "from"), b, by = "to")
  p[, gap := startB - endA]
  p[, edge_reentry := edgeA & edgeB]
  p[, max_gap := fifelse(edge_reentry, pmax(rp$edge_max_gap_frames, rp$max_gap_frames), rp$max_gap_frames)]
  p <- p[gap >= 1 - rp$overlap_tol_frames & gap <= max_gap]
  if (!nrow(p)) return(p)
  p[, h := pmin(pmax(gap, 0), rp$max_pred_frames)]
  p[, `:=`(xp = xe + vxe * h, yp = ye + vye * h)]
  p[, dist_um := sqrt((xs - xp)^2 + (ys - yp)^2)]
  p[, raw_dist_um := sqrt((xs - xe)^2 + (ys - ye)^2)]
  p[, dist_um := pmin(dist_um, raw_dist_um)]  # prediction must never make a link look worse than no prediction
  p[, allowed_um := fifelse(edge_reentry, rp$edge_base_link_um, rp$base_link_um) + rp$link_speed_um_s * pmax(gap, 0) / fps]
  p[, size_diff := abs(LA - LB) / ((LA + LB) / 2)]
  p[, area_diff := abs(AA - AB) / ((AA + AB) / 2)]
  ang <- function(x1, y1, x2, y2) {
    n1 <- sqrt(x1^2 + y1^2); n2 <- sqrt(x2^2 + y2^2)
    out <- acos(pmin(1, pmax(-1, (x1 * x2 + y1 * y2) / (n1 * n2)))) / pi
    # heading is meaningless when either fragment is barely moving (and worms reverse often): neutral 0.5
    fifelse(n1 * fps < rp$heading_min_speed_um_s | n2 * fps < rp$heading_min_speed_um_s | is.na(out), 0.5, out)
  }
  p[, heading_diff := ang(vxe, vye, vxs, vys)]
  p[, valid := dist_um <= allowed_um]
  p[, cost := rp$w_dist * dist_um / allowed_um + rp$w_gap * pmax(gap, 0) / max_gap +
        rp$w_size * coalesce(size_diff, 1) + rp$w_area * coalesce(area_diff, 1) + rp$w_heading * heading_diff]
  p[, reject_reason := fifelse(valid, NA_character_, sprintf("distance %.0f > allowed %.0f um", dist_um, allowed_um))]
  p[, .(from, to, gap, dist_um, raw_dist_um, allowed_um, size_diff, area_diff, heading_diff, cost, valid, edge_reentry, reject_reason)]
}

# ---- 4. global one-to-one assignment ---------------------------------------------------------------------------
# Jaqaman-style augmented matrix: ends (rows) x starts (cols) with a "no link" alternative for every end and start.
assign_links <- function(cand, seg_ids, c_nolink) {
  n <- length(seg_ids)
  if (!nrow(cand) || !any(cand$valid)) return(cand[0])
  C <- matrix(BIG, n, n, dimnames = list(seg_ids, seg_ids))
  v <- cand[valid == TRUE]
  C[cbind(match(v$from, seg_ids), match(v$to, seg_ids))] <- v$cost
  D <- matrix(BIG, n, n); diag(D) <- c_nolink
  L <- t(C); L[L < BIG] <- 0                        # lower-right block: dummy-to-dummy for allowed pairs
  M <- rbind(cbind(C, D), cbind(D, L))
  sol <- as.integer(clue::solve_LSAP(M))
  rows <- seq_len(n); cols <- sol[rows]
  hit <- cols <= n & C[cbind(rows, pmin(cols, n))] < BIG
  out <- data.table(from = seg_ids[rows[hit]], to = seg_ids[cols[hit]])
  merge(out, cand, by = c("from", "to"))
}

# second-best alternative for each chosen link (competing start for the end, competing end for the start, or no link)
link_margins <- function(links, cand, c_nolink) {
  if (!nrow(links)) return(links)
  v <- cand[valid == TRUE]
  links[, alt_cost := mapply(function(f, t) {
    alt <- c(v[from == f & to != t, cost], v[to == t & from != f, cost], c_nolink)
    min(alt)
  }, from, to)]
  links[, margin := alt_cost - cost]
  links[]
}

# ---- 5. collision events -------------------------------------------------------------------------------------------
# Around each merged blob, and around any place where >= 2 worm fragments end (or start) close together in space and
# time, record an event. Links whose ends fall inside an event are low confidence. Fragments entering and leaving a
# short blob are linked across it by size similarity (ambiguous identity -> low confidence).
detect_events <- function(s, rp) {
  ev <- list()
  w <- s[seg_class == "worm"]
  near <- function(x0, y0, x, y) sqrt((x - x0)^2 + (y - y0)^2) <= rp$collision_radius_um
  for (k in which(s$seg_class == "merged_blob")) {
    b <- s[k]
    ins <- w[end <= b$start + 1 & end >= b$start - rp$collision_window_frames & near(b$xs, b$ys, xe, ye)]
    outs <- w[start >= b$end - 1 & start <= b$end + rp$collision_window_frames & near(b$xe, b$ye, xs, ys)]
    ev[[length(ev) + 1]] <- data.table(event_type = "blob", blob_segment = b$segment_id, frame_start = b$start, frame_end = b$end,
                                       x_um = b$xs, y_um = b$ys, segments_in = paste(ins$segment_id, collapse = ","),
                                       segments_out = paste(outs$segment_id, collapse = ","), n_in = nrow(ins), n_out = nrow(outs),
                                       bridgeable = (b$end - b$start + 1) <= rp$max_blob_bridge_frames)
  }
  # blob-free merges/splits: >= 2 ends (or >= 2 starts) clustered in space-time
  cluster_events <- function(fr, xcol, ycol, type) {
    if (nrow(fr) < 2) return(NULL)
    o <- list()
    used <- character()
    for (i in seq_len(nrow(fr))) {
      if (fr$segment_id[i] %in% used) next
      j <- which(abs(fr[[type]] - fr[[type]][i]) <= rp$collision_window_frames &
                   near(fr[[xcol]][i], fr[[ycol]][i], fr[[xcol]], fr[[ycol]]))
      if (length(j) >= 2) {
        used <- c(used, fr$segment_id[j])
        o[[length(o) + 1]] <- data.table(
          event_type = if (type == "end") "merge_or_cross" else "split_or_cross", blob_segment = NA_character_,
          frame_start = min(fr[[type]][j]), frame_end = max(fr[[type]][j]),
          x_um = mean(fr[[xcol]][j]), y_um = mean(fr[[ycol]][j]),
          segments_in = if (type == "end") paste(fr$segment_id[j], collapse = ",") else "",
          segments_out = if (type == "start") paste(fr$segment_id[j], collapse = ",") else "",
          n_in = if (type == "end") length(j) else 0L, n_out = if (type == "start") length(j) else 0L, bridgeable = NA)
      }
    }
    rbindlist(o)
  }
  # fragments that run to the end / start at the beginning of the recording are not collision partners
  last_frame <- max(s$end); first_frame <- min(s$start)
  ev <- c(ev, list(cluster_events(w[end < last_frame & !ends_at_edge], "xe", "ye", "end"),
                   cluster_events(w[start > first_frame & !starts_at_edge], "xs", "ys", "start")))
  out <- rbindlist(ev, fill = TRUE)
  if (nrow(out)) out[, event_id := sprintf("E%02d", seq_len(.N))]
  out[]
}

# Links across short blobs: (in-fragment -> out-fragment) assignment by size + position cost.
blob_bridge_links <- function(events, s, rp) {
  if (!nrow(events)) return(data.table())
  out <- list()
  for (i in which(events$event_type == "blob" & events$bridgeable & events$n_in > 0 & events$n_out > 0)) {
    e <- events[i]
    ins <- s[segment_id %in% strsplit(e$segments_in, ",")[[1]]]
    outs <- s[segment_id %in% strsplit(e$segments_out, ",")[[1]]]
    C <- outer(seq_len(nrow(ins)), seq_len(nrow(outs)), Vectorize(function(a, b) {
      rp$w_size * abs(ins$med_length[a] - outs$med_length[b]) / ins$ref_length[a] +
        rp$w_area * abs(ins$med_area[a] - outs$med_area[b]) / ins$ref_area[a] +
        rp$w_dist * sqrt((ins$xe[a] - outs$xs[b])^2 + (ins$ye[a] - outs$ys[b])^2) / rp$collision_radius_um
    }))
    k <- min(dim(C))
    if (nrow(C) > ncol(C)) { sol <- as.integer(clue::solve_LSAP(t(C))); pr <- cbind(sol, seq_len(ncol(C))) }
    else { sol <- as.integer(clue::solve_LSAP(C)); pr <- cbind(seq_len(nrow(C)), sol) }
    out[[length(out) + 1]] <- data.table(from = ins$segment_id[pr[, 1]], to = outs$segment_id[pr[, 2]],
                                         gap = outs$start[pr[, 2]] - ins$end[pr[, 1]],
                                         dist_um = sqrt((ins$xe[pr[, 1]] - outs$xs[pr[, 2]])^2 + (ins$ye[pr[, 1]] - outs$ys[pr[, 2]])^2),
                                         cost = C[pr], event_id = e$event_id, link_type = "across_blob")
  }
  rbindlist(out)
}

# ---- 6. chains -> worm IDs ----------------------------------------------------------------------------------------------
build_chains <- function(seg_ids, links) {
  if (!nrow(links)) links <- data.table(from = character(), to = character())
  nxt <- setNames(as.character(links$to), links$from)
  prv <- setNames(as.character(links$from), links$to)
  heads <- seg_ids[!seg_ids %in% names(prv)]
  chains <- lapply(heads, function(h) { ch <- h; while (ch[length(ch)] %in% names(nxt)) ch <- c(ch, nxt[[ch[length(ch)]]]); ch })
  data.table(chain = rep(seq_along(chains), lengths(chains)), segment_id = unlist(chains),
             chain_pos = unlist(lapply(chains, seq_along)))
}
