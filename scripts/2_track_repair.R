# 2 - TRACK REPAIR: stitch WormLab's fragmented tracks into worms with a learned link model, and list every call worth
#     checking as a work list for repairing the tracks in WormLab.
#
# Inputs : output/_cache/1_ingest/ (raw per-frame data, midlines, recordings, field of view)
# Outputs: output/2_track_repair/
#   REPAIR_REPORT.md      what the repair does, how the link model was built, trained and tested, its limits,
#                         results per recording, and how to use the review queue
#   review_queue.csv      work list for repairing tracks in WormLab: one row per worm and event, sorted by recording,
#                         worm, then frame; worms first seen coming out of a clump are marked "(from clump)"
#   track_mapping.csv     every WormLab track fragment -> repaired worm, with link type, gap and confidence
#   plots/<recording>.png full-frame raw vs repaired tracks + timeline, to view next to the video
#   (machine-only data for step 3 goes to output/_cache/2_track_repair/)
#
# Parts:
#   A. Fragments     split tracks at identity jumps; classify fragments as worm / clump (2+ merged worms) / debris
#   B. Learn         fit the link model on artificial breaks in WormLab's own unbroken tracks; test on held-out recordings
#   C. Link          score every possible fragment-to-fragment link, choose links one-to-one;
#                    match worms in and out of clumps
#   D. Contacts      touching / crossing / clumping between worms; identity check across every crossing
#   E. Review        review queue, repair plots, report

source(file.path(Sys.getenv("WORMLAB_ROOT", "."), "scripts", "R", "utils_ids.R"))
source(proj_path("scripts", "R", "utils_repair.R"))
source(proj_path("scripts", "R", "utils_linkmodel.R"))
source(proj_path("scripts", "R", "utils_contact.R"))
source(proj_path("scripts", "R", "utils_plot.R"))

log_msg("2 track repair")
rp <- CFG$repair; qp <- CFG$qc; lp <- CFG$link_model; cp <- CFG$contact
recs <- as.data.table(read_rds_out(1, "recordings.rds"))
fps_of <- setNames(recs$fps, recs$recording_id)
scale_of <- setNames(recs$scale_um_per_px, recs$recording_id)
video_of <- setNames(recs$video_file, recs$recording_id)
wpr_of <- setNames(recs$wpr_file, recs$recording_id)
frames <- read_rds_out(1, "frames_raw_qc.rds")
fov <- read_rds_out(1, "ring_geometry.rds")[, .(recording_id, fov_w_um, fov_h_um)]
short_w <- function(x) sub(".*_W", "W", x)
px <- function(um, rid) round(um / scale_of[rid])
fmt_t <- function(frame, rid) round((frame - 1) / fps_of[rid], 1)

# ==== A. FRAGMENTS ======================================================================================================
sg <- make_segments(frames, rp)
frames <- sg$frames
seg <- classify_segments(segment_features(frames, rp), rp, qp)
frames <- merge(frames, seg[, .(recording_id, segment_id, seg_class)], by = c("recording_id", "segment_id"))
F <- frames[seg_class != "debris"][, unit := segment_id]
F <- add_frame_context(F, cp$crowd_radius_um)
setkey(F, recording_id, unit, frame)
log_msg("2A: ", nrow(seg), " fragments (", paste(names(table(seg$seg_class)), table(seg$seg_class), collapse = ", "), ")")

# ==== B. LEARN THE LINK MODEL ===========================================================================================
L <- learn_link_models(F, seg, recs, rp, qp, lp, fps_of)
calib <- calibration_table(L$heldout)
calib_id <- calibration_table(L$heldout_identity)
coefs <- rbind(data.table(model = "motion", term = names(L$motion$coef_std), coef_per_sd = round(L$motion$coef_std, 2)),
               data.table(model = "identity", term = names(L$identity$coef_std), coef_per_sd = round(L$identity$coef_std, 2)))
ho <- merge(L$heldout[linked == TRUE], L$baseline, by = "break_id", all.x = TRUE)
acc <- rbind(
  ho[, .(situation = "all held-out breaks", breaks = .N, model_correct_pct = round(100 * mean(chosen_truth), 1),
         nearest_rule_correct_pct = round(100 * mean(nearest_truth, na.rm = TRUE), 1))],
  ho[, .(breaks = .N, model_correct_pct = round(100 * mean(chosen_truth), 1), nearest_rule_correct_pct = round(100 * mean(nearest_truth, na.rm = TRUE), 1)),
     by = .(situation = fifelse(hard.x, "hard: near edge / turning / other worm close", "easy"))])
acc_id <- data.table(situation = "held-out long-gap identity tests", tests = nrow(L$heldout_identity),
                     model_correct_pct = round(100 * mean(L$heldout_identity$chosen_truth, na.rm = TRUE), 1),
                     closest_size_rule_correct_pct = round(100 * mean(L$baseline_identity$closest_truth, na.rm = TRUE), 1))
log_msg("2B: model trained on ", L$n$breaks, " artificial breaks in ", L$n$tracks, " good tracks; held-out accuracy ",
        round(100 * mean(L$heldout[linked == TRUE, chosen_truth]), 1), "%")

# ==== C. LINK ===========================================================================================================
link_recording <- function(rid) {
  s <- seg[recording_id == rid]
  w <- s[seg_class == "worm"]
  fps <- fps_of[[rid]]
  # every pair of worm fragments B starting 1..max_gap frames after A ends (longer window at the frame edge)
  P <- CJ(end_unit = w$segment_id, start_unit = w$segment_id)[end_unit != start_unit]
  P <- merge(P, w[, .(end_unit = segment_id, end_f = end, ee = ends_at_edge)], by = "end_unit")
  P <- merge(P, w[, .(start_unit = segment_id, start_f = start, se = starts_at_edge)], by = "start_unit")
  P[, gap := start_f - end_f]
  P <- P[gap >= 1 & gap <= fifelse(ee & se, rp$edge_max_gap_frames, rp$max_gap_frames)]
  P[, `:=`(pair_id = .I, recording_id = rid)]
  X <- if (nrow(P)) features_for(F, P[, .(pair_id, recording_id, end_unit, end_f, start_unit, start_f)], fps_of, rp, qp) else data.table()
  if (nrow(X)) {
    X[, p := predict(L$motion, X)]
    X[, valid := in_window & p >= rp$min_link_p]
    X[, `:=`(from = end_unit, to = start_unit, gap = start_f - end_f)]
    X[, cost := -log(pmax(p, 1e-9))]
  }
  links <- if (nrow(X) && any(X$valid)) assign_links(X[valid == TRUE], w$segment_id, -log(rp$min_link_p)) else data.table()
  if (nrow(links)) {
    v <- X[valid == TRUE]
    links[, c("confidence", "runner_up", "runner_up_share") := {
      r <- lapply(seq_len(.N), function(k) {
        comp <- v[(from == links$from[k] | to == links$to[k]) & !(from == links$from[k] & to == links$to[k])]
        den <- links$p[k] + sum(comp$p) + L$lambda
        if (nrow(comp)) { j <- which.max(comp$p); alt <- if (comp$from[j] == links$from[k]) comp$to[j] else comp$from[j]
          list(links$p[k] / den, alt, comp$p[j] / den) } else list(links$p[k] / den, NA_character_, NA_real_)
      })
      list(vapply(r, `[[`, 0, 1), vapply(r, function(z) as.character(z[[2]]), ""), vapply(r, `[[`, 0, 3))
    }]
    nearest <- X[in_window == TRUE, .(nearest_to = to[which.min(dist_um)]), by = from]
    links[, agrees_simple := to == nearest$nearest_to[match(from, nearest$from)]]
    links[, link_type := fifelse(edge_reentry, "edge_reentry", "gap_link")]
  }
  # clumps: worms going into a merged blob and coming out of it, matched on body-size identity cues
  events <- detect_events(s, rp)
  if (nrow(events)) events[, recording_id := rid]
  clump_links <- list()
  for (i in which(events$event_type == "blob")) {
    e <- events[i]
    used_from <- c(links$from, unlist(lapply(clump_links, `[[`, "from"))); used_to <- c(links$to, unlist(lapply(clump_links, `[[`, "to")))
    ins <- setdiff(strsplit(coalesce(e$segments_in, ""), ",")[[1]], used_from)
    outs <- setdiff(strsplit(coalesce(e$segments_out, ""), ",")[[1]], used_to)
    ins <- ins[nzchar(ins)]; outs <- outs[nzchar(outs)]
    if (!length(ins) || !length(outs) || length(ins) > rp$max_clump_worms || length(outs) > rp$max_clump_worms) next
    Q <- CJ(end_unit = ins, start_unit = outs)
    Q <- merge(Q, w[, .(end_unit = segment_id, end_f = end)], by = "end_unit")
    Q <- merge(Q, w[, .(start_unit = segment_id, start_f = start)], by = "start_unit")
    Q <- Q[start_f > end_f]
    if (!nrow(Q)) next
    Q[, `:=`(pair_id = .I, recording_id = rid)]
    XQ <- features_for(F, Q[, .(pair_id, recording_id, end_unit, end_f, start_unit, start_f)], fps_of, rp, qp,
                       w = lp$identity_window, offset = lp$identity_offset)
    XQ[, p := predict(L$identity, XQ)]
    pm <- matrix(0, length(ins), length(outs), dimnames = list(ins, outs))
    pm[cbind(match(XQ$end_unit, ins), match(XQ$start_unit, outs))] <- XQ$p
    em <- enumerate_matchings(pm, rp$clump_unmatched_weight)
    for (k in which(em$best > 0)) {
      j <- em$best[k]; mrow <- em$marginal[k, ]; mrow[j] <- -1
      alt <- if (max(mrow) > 0) outs[which.max(mrow)] else NA_character_
      xq <- XQ[end_unit == ins[k] & start_unit == outs[j]]
      closest <- XQ[end_unit == ins[k]][which.min(f_dlen + f_darea + f_dwidth), start_unit]
      clump_links[[length(clump_links) + 1]] <- data.table(from = ins[k], to = outs[j], gap = xq$start_f - xq$end_f, agrees_simple = closest == outs[j],
        dist_um = xq$dist_um, p = xq$p, confidence = em$marginal[k, j], runner_up = alt,
        runner_up_share = if (is.na(alt)) NA_real_ else max(mrow), edge_reentry = FALSE,
        link_type = "clump_link", event_id = e$event_id)
    }
  }
  links <- rbindlist(c(list(links), clump_links), fill = TRUE)
  if (!"event_id" %in% names(links)) links[, event_id := NA_character_]
  list(links = links, cand = if (nrow(X)) X[, .(recording_id = rid, from, to, gap, dist_um = round(dist_um, 1), allowed_um = round(allowed_um),
                                                  in_window, p = round(p, 4), valid, chosen = paste(from, to) %in% paste(links$from, links$to),
                                                  f_logdist, f_heading, f_speedratio, f_dlen, f_darea, f_dwidth, f_edge, f_turn, f_crowd)] else NULL,
       events = events)
}
res <- lapply(sort(unique(seg$recording_id)), function(rid) { r <- link_recording(rid); if (nrow(r$links)) r$links[, recording_id := rid]; r })
links <- rbindlist(lapply(res, `[[`, "links"), fill = TRUE)
links <- links[!is.na(from)]
cands <- rbindlist(lapply(res, `[[`, "cand"), fill = TRUE)
events <- rbindlist(lapply(res, `[[`, "events"), fill = TRUE)

# chains -> worm ids (numbered by first appearance)
chains <- rbindlist(lapply(sort(unique(seg$recording_id)), function(rid) {
  ws <- seg[recording_id == rid & seg_class == "worm"]
  ch <- build_chains(ws$segment_id, links[recording_id == rid])
  ch <- merge(ch, ws[, .(segment_id, start)], by = "segment_id")
  ord <- ch[chain_pos == 1][order(start)][, worm_n := seq_len(.N)]
  ch <- merge(ch, ord[, .(chain, worm_n)], by = "chain")
  ch[, `:=`(recording_id = rid, worm_id = sprintf("%s_W%02d", rid, worm_n))][, .(recording_id, segment_id, worm_id, chain_pos)]
}))
mapping <- merge(seg, chains, by = c("recording_id", "segment_id"), all.x = TRUE)
mapping <- merge(mapping, links[, .(recording_id, segment_id = to, link_from = from, link_type, gap_frames = gap, link_dist_um = dist_um,
                                    p_model = p, confidence, runner_up, runner_up_share, link_event = event_id)],
                 by = c("recording_id", "segment_id"), all.x = TRUE)
mapping[seg_class == "worm" & is.na(link_from), link_type := "chain_start"]
mapping[, worm_min_confidence := if (all(is.na(confidence))) NA_real_ else min(confidence, na.rm = TRUE), by = .(recording_id, worm_id)]
mapping[is.na(worm_id), worm_min_confidence := NA]
mapping[, n_segments_in_worm := if (is.na(worm_id[1])) NA_integer_ else .N, by = .(recording_id, worm_id)]
mapping[, gap_s := gap_frames / fps_of[recording_id]]
setorder(mapping, recording_id, start, segment_id)
frames_rep <- merge(frames, mapping[, .(recording_id, segment_id, worm_id)], by = c("recording_id", "segment_id"))
setorder(frames_rep, recording_id, track, frame)
log_msg("2C: ", nrow(links), " links (", paste(names(table(links$link_type)), table(links$link_type), collapse = ", "), "); ",
        uniqueN(mapping$worm_id, na.rm = TRUE), " worm identities")

# ==== D. CONTACTS =======================================================================================================
small_worms <- mapping[flag_small_object == TRUE, unique(worm_id)]
wf <- frames_rep[seg_class == "worm" & !worm_id %in% small_worms, .(recording_id, worm_id, frame, x_um, y_um)]
mid <- merge(read_rds_out(1, "midline_raw.rds"), frames_rep[seg_class == "worm" & !worm_id %in% small_worms, .(recording_id, track, frame, worm_id)],
             by = c("recording_id", "track", "frame"))
pairs <- merge(wf, wf, by = c("recording_id", "frame"), suffixes = c("_a", "_b"), allow.cartesian = TRUE)[worm_id_a < worm_id_b]
pairs[, centroid_dist_um := sqrt((x_um_a - x_um_b)^2 + (y_um_a - y_um_b)^2)]
pairs <- pairs[centroid_dist_um < cp$prefilter_um]
pcols <- grep("^[xy]_p[0-9]+$", names(mid), value = TRUE)
mk <- function(side) { m <- mid[, c("worm_id", "frame", pcols), with = FALSE]
  setnames(m, c("worm_id", pcols), c(paste0("worm_id_", side), paste0(pcols, "_", side))); m }
pairs <- merge(merge(pairs, mk("a"), by = c("worm_id_a", "frame")), mk("b"), by = c("worm_id_b", "frame"))
as_mid <- function(side) list(x = as.matrix(pairs[, paste0("x_p", 1:17, "_", side), with = FALSE]),
                              y = as.matrix(pairs[, paste0("y_p", 1:17, "_", side), with = FALSE]))
A <- as_mid("a"); B <- as_mid("b")
pairs[, midline_dist_um := min_midline_dist(A, B)]
pairs[, touching := midline_dist_um < cp$touch_um]
pairs[, crossing := FALSE]
if (any(pairs$touching)) { idx <- which(pairs$touching)
  pairs[idx, crossing := midlines_cross(list(x = A$x[idx, , drop = FALSE], y = A$y[idx, , drop = FALSE]),
                                        list(x = B$x[idx, , drop = FALSE], y = B$y[idx, , drop = FALSE]))] }
pairs <- pairs[, .(recording_id, frame, worm_a = worm_id_a, worm_b = worm_id_b, centroid_dist_um = round(centroid_dist_um, 1),
                   midline_dist_um = round(midline_dist_um, 1), touching, crossing, x_um = (x_um_a + x_um_b) / 2, y_um = (y_um_a + y_um_b) / 2)]
setorder(pairs, recording_id, worm_a, worm_b, frame)
touch_bouts <- pairs[, {
  b <- call_bouts(frame, touching, cp$merge_gap_frames, cp$min_bout_frames)
  if (!nrow(b)) NULL else b[, { inb <- frame >= start & frame <= end & touching
    .(start = start, end = end, crossed = any(crossing[frame >= start & frame <= end]), min_dist_um = min(midline_dist_um[inb]),
      x_um = mean(x_um[inb]), y_um = mean(y_um[inb])) }, by = bout]
}, by = .(recording_id, worm_a, worm_b)]
touch_bouts[, type := fifelse(crossed, "cross", "touch")]

# identity check across each crossing: did the two worms keep their identities? (endpoint cues only)
Fw <- frames_rep[seg_class == "worm" & !worm_id %in% small_worms][, unit := worm_id]
Fw <- add_frame_context(Fw, cp$crowd_radius_um); setkey(Fw, recording_id, unit, frame)
cr <- touch_bouts[type == "cross"]
if (nrow(cr)) {
  cr[, cross_id := .I]
  P4 <- cr[, .(recording_id, end_unit = c(worm_a, worm_a, worm_b, worm_b), start_unit = c(worm_a, worm_b, worm_a, worm_b),
               combo = c("aa", "ab", "ba", "bb"), end_f = start - 1L, start_f = end + 1L), by = cross_id]
  P4[, pair_id := .I]
  P4x <- P4[, .(pair_id, recording_id, end_unit, end_f, start_unit, start_f)]
  X4m <- features_for(Fw, P4x, fps_of, rp, qp)
  X4i <- features_for(Fw, P4x, fps_of, rp, qp, w = lp$identity_window, offset = lp$identity_offset)
  X4 <- merge(X4m[, .(pair_id, start_f, end_f, p_m = predict(L$motion, X4m))], X4i[, .(pair_id, p_i = predict(L$identity, X4i))], by = "pair_id")
  X4 <- merge(X4, P4[, .(pair_id, cross_id, combo)], by = "pair_id")
  X4[, p := fifelse(start_f - end_f <= rp$max_gap_frames, p_m, p_i)]
  pk <- dcast(X4, cross_id ~ combo, value.var = "p")
  pk[, p_keep := (aa * bb) / (aa * bb + ab * ba)]
  cr <- merge(cr, pk[, .(cross_id, p_keep)], by = "cross_id", all.x = TRUE)
  # raw track ids either side of the crossing end
  trk <- function(wid, f) frames_rep[worm_id == wid & frame <= f][order(-frame)][1, track]
  cr[, `:=`(track_a = mapply(trk, worm_a, end), track_b = mapply(trk, worm_b, end))]
}

# clumps: worms inside merged blobs per frame (identity-free) and attributed to identified worms entering / leaving
blob_fr <- merge(frames_rep[seg_class == "merged_blob", .(recording_id, segment_id, frame, area_um2, x_um, y_um)],
                 unique(mapping[!is.na(ref_area), .(recording_id, ref_area)]), by = "recording_id")
blob_fr[, n_in_blob := pmax(2L, coalesce(as.integer(round(area_um2 / ref_area)), 2L))]
clump_bouts <- blob_fr[, .(start = min(frame), end = max(frame), n_worms_est = max(n_in_blob), x_um = mean(x_um, na.rm = TRUE),
                           y_um = mean(y_um, na.rm = TRUE)), by = .(recording_id, segment_id)]
seg_worm <- mapping[!is.na(worm_id), .(recording_id, segment_id, worm_id, start, end)]
blob_ev <- events[event_type == "blob"]
clump_att <- rbindlist(lapply(seq_len(nrow(blob_ev)), function(i) {
  e <- blob_ev[i]
  ins <- strsplit(coalesce(e$segments_in, ""), ",")[[1]]; outs <- strsplit(coalesce(e$segments_out, ""), ",")[[1]]
  a <- seg_worm[recording_id == e$recording_id & segment_id %in% ins, .(worm_id, frame = list(seq(max(end + 1L, e$frame_start), e$frame_end))), by = segment_id]
  b <- seg_worm[recording_id == e$recording_id & segment_id %in% outs, .(worm_id, frame = list(seq(e$frame_start, max(e$frame_start, start - 1L)))), by = segment_id]
  x <- rbind(a, b)
  if (!nrow(x)) return(NULL)
  x[, .(frame = unlist(frame)), by = worm_id][, `:=`(recording_id = e$recording_id, blob_segment = e$blob_segment)]
}), fill = TRUE)
if (nrow(clump_att)) {
  clump_att <- unique(clump_att, by = c("recording_id", "worm_id", "frame"))
  who <- clump_att[, .(worms_known = paste(sort(unique(short_w(worm_id))), collapse = ",")), by = .(recording_id, segment_id = blob_segment)]
  clump_bouts <- merge(clump_bouts, who, by = c("recording_id", "segment_id"), all.x = TRUE)
} else clump_bouts[, worms_known := NA_character_]
contacts <- rbind(
  touch_bouts[, .(recording_id, type, worms = paste(short_w(worm_a), short_w(worm_b), sep = ","), n_worms = 2L, start, end,
                  min_midline_dist_um = round(min_dist_um, 1), x_um, y_um)],
  clump_bouts[, .(recording_id, type = "clump", worms = coalesce(worms_known, ""), n_worms = n_worms_est, start, end,
                  min_midline_dist_um = NA_real_, x_um, y_um)])
contacts[, `:=`(frame_start = start, frame_end = end, start_s = fmt_t(start, recording_id), end_s = fmt_t(end, recording_id),
                duration_s = round((end - start + 1) / fps_of[recording_id], 1), x_px = px(x_um, recording_id), y_px = px(y_um, recording_id))]
contacts <- contacts[, .(recording_id, type, worms, n_worms, frame_start, frame_end, start_s, end_s, duration_s, x_px, y_px, min_midline_dist_um)]
setorder(contacts, recording_id, frame_start)

# per worm / per recording contact summaries and per-frame state (for step 3)
touch_frames <- unique(rbind(pairs[touching == TRUE, .(recording_id, worm_id = worm_a, frame)], pairs[touching == TRUE, .(recording_id, worm_id = worm_b, frame)]))
tracked <- wf[, .(n_tracked = .N), by = .(recording_id, worm_id)]
wc <- Reduce(function(a, b) merge(a, b, by = c("recording_id", "worm_id"), all.x = TRUE), list(
  tracked, touch_frames[, .(n_touch = .N), by = .(recording_id, worm_id)],
  rbind(touch_bouts[, .(recording_id, worm_id = worm_a, crossed)], touch_bouts[, .(recording_id, worm_id = worm_b, crossed)])[
    , .(n_contact_bouts = .N, n_crossings = sum(crossed)), by = .(recording_id, worm_id)],
  if (nrow(clump_att)) clump_att[, .(n_clumped = .N), by = .(recording_id, worm_id)] else data.table(recording_id = character(), worm_id = character(), n_clumped = integer())))
for (col in c("n_touch", "n_contact_bouts", "n_crossings", "n_clumped")) set(wc, which(is.na(wc[[col]])), col, 0L)
worm_contact <- wc[, .(recording_id, worm_id, contact_time_s = round(n_touch / fps_of[recording_id], 1),
                       frac_time_in_contact = round(n_touch / n_tracked, 4), n_contact_bouts, n_crossings,
                       clumped_time_s = round(n_clumped / fps_of[recording_id], 1))]
all_frames <- frames[, .(n_frames_recording = max(frame)), by = recording_id][, .(frame = seq_len(n_frames_recording)), by = recording_id]
st <- merge(all_frames, wf[, .(n_tracked = .N), by = .(recording_id, frame)], by = c("recording_id", "frame"), all.x = TRUE)
st <- merge(st, touch_frames[, .(n_touching = .N), by = .(recording_id, frame)], by = c("recording_id", "frame"), all.x = TRUE)
st <- merge(st, blob_fr[, .(n_clumped = sum(n_in_blob)), by = .(recording_id, frame)], by = c("recording_id", "frame"), all.x = TRUE)
for (col in c("n_tracked", "n_touching", "n_clumped")) set(st, which(is.na(st[[col]])), col, 0L)
ne <- CFG$design$worms_per_ring
st[, `:=`(n_alone = n_tracked - n_touching, n_clumped = pmin(n_clumped, pmax(0L, ne - n_tracked)))]
st[, n_not_visible := pmax(0L, ne - n_tracked - n_clumped)]
log_msg("2D: ", nrow(touch_bouts), " touch bouts (", nrow(cr), " crossings), ", nrow(clump_bouts), " clumps")

# ==== E. REVIEW QUEUE ===================================================================================================
endpos <- mapping[, .(recording_id, segment_id, orig_track, start, end, xs, ys, xe, ye)]
lk <- merge(links, endpos[, .(recording_id, from = segment_id, from_track = orig_track, frame_lost = end, xl = xe, yl = ye)], by = c("recording_id", "from"))
lk <- merge(lk, endpos[, .(recording_id, to = segment_id, to_track = orig_track, frame_found = start, xf = xs, yf = ys)], by = c("recording_id", "to"))
lk <- merge(lk, mapping[, .(recording_id, to = segment_id, worm_id)], by = c("recording_id", "to"))
q_links <- lk[, .(review_id = sprintf("%s_%s_to_%s", recording_id, from, to), recording_id, event_type = link_type,
                  worm_id = short_w(worm_id), from_segment = from, to_segment = to, from_track, to_track, frame_lost, frame_found,
                  x_lost = xl, y_lost = yl, x_found = xf, y_found = yf, confidence, runner_up, runner_up_share,
                  agrees_with_simple_rule = agrees_simple,
                  what_to_check = fcase(
                    link_type == "clump_link", sprintf("Worm went into a clump of touching worms and came out %.0f s later; is it the same worm? Matched on body size only.", gap / fps_of[recording_id]),
                    link_type == "edge_reentry", sprintf("Worm left the frame edge and came back %.1f s later; same worm?", gap / fps_of[recording_id]),
                    default = sprintf("Track broke for %.1f s; is the fragment that starts at the found position the same worm?", gap / fps_of[recording_id])))]
# unlinked fragments: a new identity that appears mid-recording
first_frame <- frames[, .(f0 = min(frame)), by = recording_id]
ul <- mapping[seg_class == "worm" & link_type == "chain_start" & !flag_small_object & n_frames >= rp$min_seg_frames]
ul <- merge(ul, first_frame, by = "recording_id")[start > f0 + rp$vel_window]
ul_guess <- rbindlist(lapply(seq_len(nrow(ul)), function(i) {
  u <- ul[i]
  ends <- mapping[recording_id == u$recording_id & seg_class == "worm" & end < u$start & !segment_id %in% links[recording_id == u$recording_id, from]]
  if (!nrow(ends)) return(data.table(segment_id = u$segment_id, recording_id = u$recording_id, guess = NA_character_, share = NA_real_, agrees_simple = NA, guess_worm = NA_character_, guess_end = NA_integer_))
  Q <- ends[, .(pair_id = .I, recording_id = u$recording_id, end_unit = segment_id, end_f = end, start_unit = u$segment_id, start_f = u$start)]
  XQ <- features_for(F, Q, fps_of, rp, qp, w = lp$identity_window, offset = lp$identity_offset)
  if (!nrow(XQ)) return(NULL)
  XQ[, p := predict(L$identity, XQ)]
  j <- which.max(XQ$p)
  data.table(segment_id = u$segment_id, recording_id = u$recording_id, guess = XQ$end_unit[j], share = XQ$p[j] / (sum(XQ$p) + L$lambda_id),
             agrees_simple = XQ$end_unit[j] == XQ$end_unit[which.min(XQ$f_dlen + XQ$f_darea + XQ$f_dwidth)],
             guess_worm = short_w(ends[segment_id == XQ$end_unit[j], worm_id]), guess_end = XQ$end_f[j])
}), fill = TRUE)
q_unl <- if (nrow(ul)) merge(ul, ul_guess, by = c("recording_id", "segment_id"), all.x = TRUE)[, .(
  review_id = sprintf("%s_%s_unlinked", recording_id, segment_id), recording_id, event_type = "unlinked_fragment",
  worm_id = short_w(worm_id), from_segment = guess, to_segment = segment_id, from_track = NA_integer_, to_track = orig_track,
  frame_lost = guess_end, frame_found = start, x_lost = NA_real_, y_lost = NA_real_, x_found = xs, y_found = ys,
  confidence = share, runner_up = NA_character_, runner_up_share = NA_real_, agrees_with_simple_rule = agrees_simple,
  what_to_check = fifelse(is.na(guess), "New identity appears mid-recording with no earlier fragment free to continue it.",
                          sprintf("New identity appears mid-recording without a link. Best guess: continues %s (fragment %s); confidence is for that guess.", guess_worm, guess)))] else NULL
q_cross <- if (nrow(cr)) cr[, .(review_id = sprintf("%s_cross_t%d_t%d_F%d", recording_id, track_a, track_b, end + 1L), recording_id,
                                event_type = "crossing", worm_id = paste(short_w(worm_a), short_w(worm_b), sep = ","),
                                worm_a = short_w(worm_a), worm_b = short_w(worm_b),
                                from_segment = NA_character_, to_segment = NA_character_, from_track = track_a, to_track = track_b,
                                frame_lost = start, frame_found = end, x_lost = x_um, y_lost = y_um, x_found = x_um, y_found = y_um,
                                confidence = p_keep, runner_up = fifelse(is.na(p_keep), NA_character_, "identities swapped"), runner_up_share = 1 - p_keep,
                                what_to_check = fifelse(is.na(p_keep),
                                  sprintf("Two worms crossed for %.1f s; one of the tracks starts or ends at the crossing, so there is not enough track on both sides to score it. Did they keep their identities?", (end - start + 1) / fps_of[recording_id]),
                                  sprintf("Two worms crossed for %.1f s and WormLab kept both tracks; did they keep their identities? Confidence = probability they did (end-point cues only).", (end - start + 1) / fps_of[recording_id])))] else NULL
q_small <- mapping[flag_small_object == TRUE, .(review_id = sprintf("%s_%s_small", recording_id, segment_id), recording_id, event_type = "small_object",
                                               worm_id = short_w(worm_id), from_segment = NA_character_, to_segment = segment_id,
                                               from_track = NA_integer_, to_track = orig_track, frame_lost = end, frame_found = start,
                                               x_lost = xe, y_lost = ye, x_found = xs, y_found = ys, confidence = NA_real_,
                                               runner_up = NA_character_, runner_up_share = NA_real_,
                                               what_to_check = sprintf("Object is %.0f%% of a normal worm's area: debris or a real worm? (excluded from analysis)", 100 * med_area / ref_area))]
queue <- rbindlist(list(q_links, q_unl, q_cross, q_small), fill = TRUE)
queue[, `:=`(confidence = round(confidence, 3), runner_up_share = round(runner_up_share, 3))]
queue[, tracks := fifelse(is.na(to_track), NA_character_, fifelse(is.na(from_track), paste0("t", to_track), paste0("t", from_track, fifelse(event_type == "crossing", " & t", " -> t"), to_track)))]
setorder(queue, recording_id, frame_lost, frame_found)

# ---- review_queue.csv: a work list for repairing tracks in WormLab ------------------------------------------------------
# One row per worm and event (a crossing is listed under both of its worms), sorted recording -> worm -> frame, so the
# tech can open a recording and step through worm 1's events in frame order, then worm 2's, and so on.
cross_rows <- if (nrow(queue[event_type == "crossing"])) rbind(
  queue[event_type == "crossing"][, `:=`(worm_id = worm_a, other = worm_b)],
  queue[event_type == "crossing"][, `:=`(worm_id = worm_b, other = worm_a)]) else NULL
if (!is.null(cross_rows)) cross_rows[, what_to_check := sprintf("Crossed %s. %s", other, what_to_check)]
work <- rbind(queue[event_type != "crossing"], cross_rows, fill = TRUE)
# worms first seen coming out of a clump (marked in this file only): the worm's first fragment starts within
# collision_radius_um of a clump, during the clump or up to collision_window_frames after it, so who it was before is unknown
blob_xy <- frames_rep[seg_class == "merged_blob", .(recording_id, frame, bx = x_um, by = y_um)]
starts <- mapping[link_type == "chain_start", .(recording_id, worm_id, start, xs, ys)]
from_clump <- starts[, .(from_clump = {
  b <- blob_xy[recording_id == .BY$recording_id & frame >= start - rp$collision_window_frames & frame <= start]
  nrow(b) > 0 && min(sqrt((b$bx - xs)^2 + (b$by - ys)^2), na.rm = TRUE) <= rp$collision_radius_um
}), by = .(recording_id, worm_id)][from_clump == TRUE][, worm_id := short_w(worm_id)]
work <- merge(work, unique(from_clump), by = c("recording_id", "worm_id"), all.x = TRUE)
work[, `:=`(worm_n = as.integer(sub("^W", "", worm_id)), frame_key = coalesce(frame_lost, frame_found),
            recording_name = sub("\\.wpr$", "", wpr_of[recording_id]), video_file = video_of[recording_id])]
work[from_clump == TRUE, worm_id := paste(worm_id, "(from clump)")]
setorder(work, recording_id, worm_n, frame_key, frame_found, na.last = TRUE)
work <- work[, .(recording_name, confidence, event_type, recording_id, video_file, worm_id, tracks, frame_lost, frame_found, what_to_check)]
write_table(work, 2, "review_queue.csv")
log_msg("2E: review queue ", nrow(queue), " events -> ", nrow(work), " work-list rows; ", uniqueN(from_clump), " worms marked (from clump)")

# ---- repair plots (full video frame, to view next to the video) --------------------------------------------------------
touch_runs <- touch_frames[order(recording_id, worm_id, frame)][, call_bouts(frame, rep(TRUE, .N), cp$merge_gap_frames, cp$min_bout_frames),
                                                                 by = .(recording_id, worm_id)]
plot_recording <- function(rid) {
  f <- frames_rep[recording_id == rid]; mp <- mapping[recording_id == rid]
  fps <- fps_of[[rid]]; rec <- recs[recording_id == rid]; g <- fov[recording_id == rid]; sc <- rec$scale_um_per_px
  thin <- f[frame %% 2 == 0 | frame == 1]
  geo <- list(annotate("rect", xmin = 0, xmax = g$fov_w_um, ymin = 0, ymax = g$fov_h_um, fill = NA, colour = INK_MUTED, linewidth = 0.4),
    scale_x_continuous(breaks = seq(0, 20000, 2000), sec.axis = sec_axis(~ . / sc, name = "px", breaks = seq(0, 3000, 500))),
    scale_y_reverse(breaks = seq(0, 20000, 2000), sec.axis = sec_axis(~ . / sc, name = "px", breaks = seq(0, 3000, 500))),
    coord_equal(xlim = c(0, g$fov_w_um), ylim = c(g$fov_h_um, 0), expand = FALSE, clip = "on"),
    labs(x = "um", y = "um"), theme_qc(11), theme(legend.position = "none", panel.grid.major = element_line(colour = GRID, linewidth = 0.2)))
  se <- function(d) d[, .(xs = x_um[1], ys = y_um[1], xe = x_um[.N], ye = y_um[.N]), by = id]
  marks <- function(s, cols) list(
    geom_point(data = s, aes(xs, ys, fill = id), shape = 21, size = 3.2, colour = INK, stroke = 0.5),
    geom_point(data = s, aes(xe, ye, colour = id), shape = 22, size = 3.2, stroke = 1.1, fill = SURFACE),
    ggrepel::geom_text_repel(data = s, aes(xs, ys, label = id), size = 3.4, colour = INK, fontface = "bold", max.overlaps = 60,
                             segment.colour = INK_MUTED, min.segment.length = 0, seed = 1, bg.color = SURFACE, bg.r = 0.12),
    scale_fill_manual(values = cols), scale_colour_manual(values = cols))
  greys <- list(geom_point(data = thin[seg_class == "debris"], aes(x_um, y_um), colour = INK_MUTED, shape = 4, size = 0.9),
                geom_path(data = thin[seg_class == "merged_blob"], aes(x_um, y_um, group = segment_id), colour = INK_MUTED, linewidth = 1.8, alpha = 0.5))
  real <- mp[seg_class == "worm", unique(orig_track)]
  tcol <- entity_colours(paste0("t", sort(real)))
  pa <- ggplot() + greys + geom_path(data = thin[track %in% real], aes(x_um, y_um, group = track, colour = paste0("t", track)), linewidth = 0.45) +
    marks(se(f[track %in% real][, id := paste0("t", track)]), tcol) + labs(title = "Raw tracks") + geo
  wlab <- short_w(mp[seg_class == "worm", sort(unique(worm_id))]); wcol <- entity_colours(wlab)
  thin[, wlab := short_w(worm_id)]
  fb <- f[seg_class == "worm"][, id := short_w(worm_id)]; setorder(fb, id, frame)
  conn <- mp[!is.na(link_from)][mp, on = .(recording_id, link_from = segment_id), nomatch = 0L, .(x = i.xe, y = i.ye, xend = x.xs, yend = x.ys)]
  pb <- ggplot() + greys +
    geom_path(data = thin[seg_class == "worm"], aes(x_um, y_um, group = paste(track, segment_id), colour = wlab), linewidth = 0.45) +
    geom_segment(data = conn, aes(x, y, xend = xend, yend = yend), colour = INK, linetype = "22", linewidth = 0.6) +
    marks(se(fb), wcol) + labs(title = "Repaired worms") + geo
  rows <- c(wlab, "clump"); ypos <- setNames(rev(seq_along(rows)), rows)
  gs <- mp[seg_class != "debris"][, row := fifelse(seg_class == "worm", short_w(worm_id), "clump")][, y := ypos[row]]
  gl <- mp[!is.na(link_from)][mp, on = .(recording_id, link_from = segment_id), nomatch = 0L,
          .(y = ypos[short_w(x.worm_id)], t = (i.end / fps + (x.start - 1) / fps) / 2, confidence = x.confidence)]
  tr <- touch_runs[recording_id == rid][, y := ypos[short_w(worm_id)] - 0.3]
  t_max <- max(f$frame) / fps
  pc <- ggplot() +
    geom_segment(data = gs, aes(x = (start - 1) / fps, xend = end / fps, y = y, yend = y, colour = fifelse(seg_class == "worm", row, "clump")), linewidth = 3) +
    geom_segment(data = tr, aes(x = (start - 1) / fps, xend = end / fps, y = y, yend = y), colour = INK, linewidth = 1.2) +
    scale_colour_manual(values = c(wcol, clump = INK_MUTED), guide = "none") +
    scale_y_continuous(breaks = ypos, labels = names(ypos), expand = expansion(add = 0.6)) +
    scale_x_continuous(breaks = seq(0, t_max + 30, 30), limits = c(0, t_max), expand = expansion(add = 3)) +
    labs(title = "Timeline", x = "s", y = NULL) + theme_qc(11) + theme(panel.grid.major.y = element_blank())
  if (nrow(gl)) {
    gl[, `:=`(lab = sprintf("%.0f", 100 * confidence), band = cut(confidence, c(-Inf, 0.5, 0.9, Inf), labels = c("lo", "mid", "hi")))]
    pc <- pc + geom_point(data = gl, aes(t, y, fill = band), shape = 21, size = 6, colour = SURFACE, stroke = 0.6) +
      geom_text(data = gl, aes(t, y, label = lab), size = 2.6, colour = SURFACE, fontface = "bold") +
      scale_fill_manual(values = c(hi = PAL_STATUS[["good"]], mid = PAL_STATUS[["warning"]], lo = PAL_STATUS[["critical"]]), guide = "none")
  }
  p <- (pa | pb) / pc + plot_layout(heights = c(2.3, 1)) +
    plot_annotation(title = sprintf("%s  ·  %s", rid, rec$genotype),
                    caption = sprintf("%s     ● start  □ end  - - link  grey = clump  black tick = touching  number = link confidence (%%)", rec$video_file),
                    theme = theme_qc(12) + theme(plot.caption = element_text(colour = INK_2, hjust = 0)))
  save_plot(p, 2, "plots", paste0(rid, ".png"), width = 20, height = 13)
}
for (rid in sort(unique(mapping$recording_id))) plot_recording(rid)

# ---- tables ---------------------------------------------------------------------------------------------------------------
mapping[, flags := sub(";$", "", paste0(fifelse(flag_small_object, "small_object;", ""), fifelse(flag_stationary, "stationary;", ""),
                                        fifelse(starts_at_edge, "starts_at_edge;", ""), fifelse(ends_at_edge, "ends_at_edge;", "")))]
write_table(mapping[, .(recording_id, wormlab_track = orig_track, fragment = segment_id, class = seg_class, worm_id,
                        start_frame = start, end_frame = end, linked_from = link_from, link_type, gap_s = round(gap_s, 1),
                        confidence = round(confidence, 3), flags)],
            2, "track_mapping.csv")
summ <- mapping[, .(tracks = uniqueN(orig_track), fragments = .N, debris = sum(seg_class == "debris"), clumps = sum(seg_class == "merged_blob"),
                    links = sum(!is.na(link_from)), identities = uniqueN(worm_id, na.rm = TRUE),
                    lowest_conf = suppressWarnings(round(min(confidence, na.rm = TRUE), 2))), by = recording_id]
summ[!is.finite(lowest_conf), lowest_conf := NA]
summ <- merge(summ, queue[, .(review_events = .N), by = recording_id], by = "recording_id", all.x = TRUE)
# event-level queue (one row per event; the CSV work list repeats crossings per worm) for step 3's counts
save_cache(queue[, .(recording_id, event_type, confidence)], 2, "review_events.rds")
save_cache(frames_rep, 2, "frames_repaired.rds")
save_cache(mapping, 2, "segment_mapping.rds")
save_cache(worm_contact, 2, "worm_contact.rds")
save_cache(st, 2, "frame_status.rds")
save_cache(contacts, 2, "contacts.rds")
save_cache(L[c("motion", "identity", "lambda", "lambda_id", "n")], 2, "link_models.rds")

# ---- REPAIR_REPORT.md ------------------------------------------------------------------------------------------------------
fmt_tbl <- function(df) { df <- as.data.frame(df)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(df))),
    apply(df, 1, function(r) paste0("| ", paste(ifelse(is.na(r), "-", trimws(r)), collapse = " | "), " |"))) }
term_plain <- c("(Intercept)" = "baseline", f_logdist = "distance from predicted position", f_loggap = "gap length",
                f_heading = "change of direction", f_speedratio = "change of speed", f_dlen = "body length difference",
                f_darea = "body area difference", f_dwidth = "body width difference", f_edge = "distance from frame edge",
                f_turn = "turning before the break", f_omega = "omega bend before the break", f_crowd = "other worms nearby",
                "f_logdist:f_loggap" = "distance x gap", "f_logdist:f_edge" = "distance x edge distance",
                "f_logdist:f_turn" = "distance x turning", "f_logdist:f_crowd" = "distance x worms nearby",
                "f_dlen:f_loggap" = "length difference x gap", "f_darea:f_loggap" = "area difference x gap")
coefs[, meaning := term_plain[term]]
real_links <- queue[event_type %in% c("gap_link", "edge_reentry", "clump_link")]
disagree <- real_links[agrees_with_simple_rule == FALSE]
n_ev <- events[, .N, by = event_type]
md <- c(
  "# Step 2 - Track repair report", "",
  sprintf("Generated %s by `scripts/2_track_repair.R`. Settings: `scripts/config.yml` (sections `repair`, `link_model`, `contact`). Model code: `scripts/R/utils_linkmodel.R`.",
          format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Summary",
  sprintf("- %d WormLab tracks became %d fragments: %d debris, %d clumps (2+ touching worms detected as one object), %d worm fragments.",
          sum(summ$tracks), sum(summ$fragments), sum(summ$debris), sum(summ$clumps), sum(seg$seg_class == "worm")),
  sprintf("- %d links re-joined worm fragments, giving %d worm identities for %d recordings x %d worms = %d real worms.",
          nrow(links), sum(summ$identities), nrow(summ), CFG$design$worms_per_ring, nrow(summ) * CFG$design$worms_per_ring),
  sprintf("- `review_queue.csv` lists %d events to check while repairing the tracks in WormLab (%d rows, because a crossing is listed under both worms): %s.", nrow(queue), nrow(work),
          paste(queue[, .N, by = event_type][, sprintf("%d %s", N, gsub("_", " ", event_type))], collapse = ", ")),
  sprintf("- On held-out recordings the link model picked the right continuation %.1f%% of the time; the simple nearest-position rule %.1f%%. The model is not more accurate than common sense at *choosing*; what it adds is a calibrated confidence for each call, which shows which calls in the review queue are least certain.",
          acc[1, model_correct_pct], acc[1, nearest_rule_correct_pct]), "",
  "## 1. What the repair does",
  "Rules (fixed thresholds in `config.yml`, no learning):",
  sprintf("1. **Cut** each WormLab track where its centroid jumps > %d um in one frame or its area suddenly changes by > %.0f%% (another worm merging or leaving).", rp$jump_min_um, 100 * rp$size_step_frac),
  sprintf("2. **Classify** each fragment: *debris* (< %d frames and moving < %d um, or impossible size), *clump* (area or length > %.1fx the recording's typical single worm), otherwise *worm*.",
          rp$min_seg_frames, rp$min_seg_path_um, rp$blob_area_ratio),
  sprintf("3. **Candidates**: fragment B is a candidate continuation of fragment A if B starts 1-%d frames (%.0f s) after A ends - up to %d frames if both are at the frame edge - and within reach (%d um + %d um/s x gap).",
          rp$max_gap_frames, rp$max_gap_frames / 14, rp$edge_max_gap_frames, rp$base_link_um, rp$link_speed_um_s),
  "",
  "Learned (the link model, sections 2-6):",
  "4. **Score** every candidate with the probability that it is the same worm.",
  sprintf("5. **Choose** links one-to-one across the whole recording so the total probability is highest (Hungarian algorithm), never linking two fragments that overlap in time, and only if the probability is at least %.1f.", rp$min_link_p),
  "6. **Clumps and crossings**: match worms going into and out of clumps on body size; for every crossing, estimate whether the two worms kept their identities.",
  "",
  "## 2. Why a model",
  "Fixed rules have to guess how much each cue matters - e.g. how far a worm can plausibly move during a 3 s gap, or whether body size or position should win when they disagree - and the right answer changes near the frame edge (only part of the body is visible) or during a turn (position is hard to predict). Instead of guessing, the weights are fitted to cases where the right answer is known, and the result is a probability that can be checked against held-out data.", "",
  "## 3. What the model is",
  "Two **logistic regressions** - the same kind of model as a standard dose-response or presence/absence fit, not a neural network. Each one adds up a few measured differences, each multiplied by a fitted weight, and converts the sum into a probability between 0 and 1. A small ridge penalty (shrinking weights towards 0) is used because clean training data separate the classes almost perfectly, which would otherwise make the weights unstable.", "",
  "- **Motion model** (gaps up to 5 s, or 30 s at the frame edge): `p = logistic( b0 + b1*distance + b2*gap + b3*direction change + b4*speed change + b5*length diff + b6*area diff + b7*width diff + b8*edge + b9*turning + b10*omega + b11*crowding + distance x (gap, edge, turning, crowding) )`",
  "- **Identity model** (clumps and long gaps, where position is no longer informative): body length, area and width differences, gap length, and size x gap.", "",
  "What is measured (all from the 1 s of track either side of the break; 3 s, 1 s away from the clump, for the identity model):", "",
  fmt_tbl(FEATURE_DOC[, .(feature, measures = meaning)]), "",
  "Fitted weights, per 1 standard deviation of each measure (comparable across measures). Negative = makes a link less likely. Largest first:", "",
  fmt_tbl(coefs[model == "motion" & term != "(Intercept)"][order(-abs(coef_per_sd))][, .(motion_model = meaning, weight = coef_per_sd)]), "",
  sprintf("How to read the top motion terms: the further fragment B starts from where A was heading, the less likely the link (distance %s). The distance x edge-distance term (%s) means distance counts %s when the break happens far from the frame edge, i.e. near the edge larger jumps are tolerated, because only part of the worm is visible there.",
          coefs[model == "motion" & term == "f_logdist", coef_per_sd], coefs[model == "motion" & term == "f_logdist:f_edge", coef_per_sd],
          if (coefs[model == "motion" & term == "f_logdist:f_edge", coef_per_sd] < 0) "more" else "less"), "",
  fmt_tbl(coefs[model == "identity" & term != "(Intercept)"][order(-abs(coef_per_sd))][, .(identity_model = meaning, weight = coef_per_sd)]), "",
  "## 4. Where the training answers come from",
  sprintf("- **No human labels.** WormLab follows most worms without a break for long stretches. %d such tracks (each at least %d s long) are taken as ground truth.",
          L$n$tracks, round(lp$min_train_frames / 14)),
  sprintf("- **Artificial breaks.** In each track up to %d points are chosen and a gap of 1 to %d frames is cut out (up to %d near the edge). The piece after the gap is the right answer. Points near the frame edge, in turns or omega bends, or with another worm within 1 mm are %dx more likely to be chosen, because that is where real breaks happen: %d of %d breaks were at such places.",
          lp$breaks_per_track, rp$max_gap_frames, rp$edge_max_gap_frames, lp$hard_case_weight + 1, L$n$hard_breaks, L$n$breaks),
  sprintf("- **Wrong answers.** Every other worm visible at the moment the gap ends, and within reach, is a wrong candidate (%d in total). For the identity model, the same worm 5-200 s later is the right answer and every other worm at that time is wrong (%d tests).",
          L$n$impostors, L$n$identity_pairs),
  "- **Key assumption:** WormLab's unbroken tracks are correct. If WormLab silently swapped two worms inside a track, the model learned from that mistake. The crossing check (section 6) and the repair of every queued event in WormLab are the safeguards.", "",
  "## 5. How it was tested",
  sprintf("The model was fitted on %d recordings and tested on the other %d (split within each strain), so every test break comes from recordings it never saw. The final model used on the data was then refitted on all recordings. The nearest-position rule (pick the candidate closest to where the worm was heading) is shown as a common-sense baseline.",
          L$n_heldout$train_recordings, L$n_heldout$recordings), "",
  fmt_tbl(acc), "",
  fmt_tbl(acc_id), "",
  "Does the confidence mean what it says? Held-out links grouped by their confidence (motion model):", "",
  fmt_tbl(calib[, .(confidence = bin, links = n_links, mean_confidence, fraction_correct = observed_correct)]), "",
  "**Reading this:** for short gaps both the model and the simple rule are almost always right; the model's advantage is that it says *how sure* it is, shown as `confidence` in the review queue. For clumps and long gaps, body size separates same-strain worms only weakly (see the identity row), so those links are rarely made and appear in the review queue as unlinked fragments.", "",
  "## 6. How it is used on the real data",
  sprintf("- **Confidence of a link** = its probability / (its probability + probabilities of all competing candidates for the same end or start + %.2g for 'none of them'). With no competitor and a high probability it is close to 1; two similar candidates give about 0.5 each.", L$lambda),
  "- **Clumps**: every way of matching worms in to worms out (including 'left unseen') is weighed by the identity model; a link's confidence is the share of the total weight held by matchings that contain it.",
  "- **Crossings**: when two worms cross and WormLab keeps both tracks, the before/after ends are scored both ways; confidence = probability the identities were kept. Swaps are never changed automatically.",
  sprintf("- **Simple-rule check**: for each applied link, the report checks whether the nearest-position rule (links) or closest-body-size rule (clump links) would have made the same call. %d of %d applied links disagree%s. These are worth a closer look in WormLab.",
          nrow(disagree), nrow(real_links), if (nrow(disagree)) paste0(": ", paste(disagree[, sprintf("%s %s (%s, frame %d)", recording_id, worm_id, tracks, frame_found)], collapse = "; ")) else ""), "",
  "## 7. Limits - when not to trust it",
  "- Artificial breaks in clean tracks are easier than real ones, which happen at collisions and edges. Expect real accuracy to be somewhat lower than the test table, especially for edge re-entries with long gaps (beyond most training gaps).",
  "- Body size barely tells same-strain worms apart, so identity after a long clump is genuinely uncertain. Those cases are left unlinked rather than guessed.",
  "- Crossing confidence uses only the positions just before and after the crossing, not WormLab's continuous tracking through it, so it is pessimistic for long crossings.",
  "- Debris / clump classes are threshold rules; `small_object` items in the queue are worm-sized-but-small detections that were excluded.", "",
  "## 8. Results per recording",
  fmt_tbl(summ), "",
  "## 9. How to use the review queue",
  "Track repair is finished by hand in WormLab. The research tech uses `review_queue.csv` as a work list while repairing the tracks (and adding direction) in WormLab, then re-exports all data into the data folder with a `repair` suffix. Step 1 then reads the repaired files instead of the originals.",
  "1. Open `review_queue.csv`. It is sorted by recording, then worm, then frame.",
  "2. Open the recording's WormLab project (`recording_name`). Take worm W01 first and step through its rows in frame order, then W02, and so on; then go on to the next recording.",
  "3. At each row, go to `frame_lost` / `frame_found`, answer `what_to_check`, and fix the track in WormLab if needed. The full-frame plots in `plots/` show every track and link for comparison.",
  "4. When all recordings are done, re-export all data with the `repair` suffix and rerun `Rscript scripts/run_all.R`.", "",
  "### Columns of `review_queue.csv`",
  "| column | meaning |", "|---|---|",
  "| `recording_name` | WormLab project to open (the `.wpr` file name). |",
  "| `confidence` | The model's estimated probability that the automatic call is right (section 6). **Blank = not scored**: a crossing where one track starts or ends inside it, an unlinked fragment with no earlier fragment free to continue it, or a small object (a size rule, not a link). |",
  "| `event_type` | `edge_reentry` (worm left the frame and came back), `gap_link` (track lost and found again inside the frame), `clump_link` (worm matched across a clump), `unlinked_fragment` (new identity mid-recording, not linked), `crossing` (two tracked worms crossed; listed under each of the two worms), `small_object` (too small to be a whole worm). |",
  "| `recording_id`, `video_file` | The pipeline's recording ID and the video. |",
  "| `worm_id` | Worm identity after the automatic repair. `(from clump)` = WormLab first saw this worm coming out of a clump of merged worms, so who it was before the clump is unknown. This label appears only in this file. |",
  "| `tracks` | WormLab track numbers: `t3 -> t8` = track 3 was linked to track 8; `t2 & t5` = tracks 2 and 5 crossed. |",
  "| `frame_lost`, `frame_found` | Frame where the worm was lost and where it was found again. For a crossing: the first and last frame of the overlap. |",
  "| `what_to_check` | The question to answer in WormLab, in plain words. For a crossing it starts with the other worm, e.g. `Crossed W05.` |", "")
writeLines(md, out_path(2, "REPAIR_REPORT.md"))
log_msg("2 done: ", uniqueN(mapping$worm_id, na.rm = TRUE), " worm identities; ", nrow(queue), " review events (", nrow(work), " work-list rows)")
