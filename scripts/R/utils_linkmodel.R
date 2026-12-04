# Learned link model: how likely is it that fragment B is the continuation of fragment A?
#
# Trained self-supervised on WormLab's own long, unbroken worm tracks: we cut an artificial gap into a good track
# (the true continuation is known) and treat every other worm in view at that moment as a wrong candidate. Break points
# are over-sampled where real breaks happen (near the frame edge, during turns, near other worms), so the model learns
# how much each cue can be trusted in those situations.
#
# Two models:
#   motion model    short gaps (<= repair.max_gap_frames, or edge_max_gap_frames at the frame edge): position predicted
#                   from velocity, heading, speed, body size, plus context (edge, turning, crowding) and interactions
#   identity model  long gaps (merged clumps, long absences): body length / area / width differences and gap length only
#
# All descriptors are computed by the same functions for training breaks and for real candidates.

LM_MOTION_FORMULA <- y ~ f_logdist + f_loggap + f_logdist:f_loggap + f_heading + f_speedratio +
  f_dlen + f_darea + f_dwidth + f_edge + f_logdist:f_edge + f_turn + f_logdist:f_turn + f_omega +
  f_crowd + f_logdist:f_crowd
LM_IDENTITY_FORMULA <- y ~ f_dlen + f_darea + f_dwidth + f_loggap + f_dlen:f_loggap + f_darea:f_loggap

FEATURE_DOC <- data.table(
  feature = c("f_logdist", "f_loggap", "f_heading", "f_speedratio", "f_dlen", "f_darea", "f_dwidth",
              "f_edge", "f_turn", "f_omega", "f_crowd"),
  group = c("motion", "motion", "motion", "motion", "body", "body", "body", "context", "context", "context", "context"),
  meaning = c("log(1 + distance in um between B's first position and A's velocity-extrapolated position)",
              "log(gap in frames between A's last and B's first frame)",
              "direction change between A's last 1 s of motion and B's first 1 s (0 = same, 1 = opposite; 0.5 if either is barely moving)",
              "|log speed ratio| between A's last 1 s and B's first 1 s",
              "|log ratio| of median body length (A's last 1 s vs B's first 1 s)",
              "|log ratio| of median body area",
              "|log ratio| of median body width",
              "log(1 + distance of A's end from the frame edge, um)",
              "how sharply A was turning in its last 1 s (radians)",
              "A was in an omega bend in its last 1 s",
              "number of other worms within contact.crowd_radius_um of A's end"))

# ---- per-frame context ---------------------------------------------------------------------------------------------
# F: frames with recording_id, unit (segment or worm id), frame, x_um, y_um. Adds turn7 (heading change over 0.5 s)
# and n_near (other units within radius in the same frame).
add_frame_context <- function(F, radius) {
  setorder(F, recording_id, unit, frame)
  F[, `:=`(dx = x_um - shift(x_um, 7L), dy = y_um - shift(y_um, 7L)), by = .(recording_id, unit)]
  F[, a := atan2(dy, dx)]
  F[, turn7 := abs(atan2(sin(a - shift(a, 7L)), cos(a - shift(a, 7L)))), by = .(recording_id, unit)]
  F[sqrt(dx^2 + dy^2) < 20 | is.na(turn7), turn7 := 0]          # direction is noise when the worm barely moves
  F[, c("dx", "dy", "a") := NULL]
  near <- F[F, on = .(recording_id, frame), allow.cartesian = TRUE, nomatch = 0L,
            .(recording_id, frame, unit = i.unit, other = x.unit, d = sqrt((x.x_um - i.x_um)^2 + (x.y_um - i.y_um)^2))]
  near <- near[unit != other & d < radius, .(n_near = .N), by = .(recording_id, unit, frame)]
  F[near, n_near := i.n_near, on = .(recording_id, unit, frame)]
  F[is.na(n_near), n_near := 0L]
  F[]
}

# ---- descriptors of a fragment end / start ----------------------------------------------------------------------------
# K: key_id, recording_id, unit, f (the end frame for side = "end", the start frame for side = "start").
# Uses the w frames up to f (end) or from f (start).
fragment_desc <- function(F, K, side, w, fps) {
  K <- copy(K)
  if (side == "end") K[, `:=`(lo = f - w + 1L, hi = f)] else K[, `:=`(lo = f, hi = f + w - 1L)]
  win <- F[K, on = .(recording_id, unit, frame >= lo, frame <= hi), nomatch = 0L,
           .(key_id, fr = x.frame, x = x.x_um, y = x.y_um, len = x.length_um, area = x.area_um2, wid = x.width_um,
             edge = x.dist_fov_edge_um, om = x.omega_bend, turn = x.turn7, near = x.n_near)]
  setorder(win, key_id, fr)
  win[, {
    n <- .N; k <- min(3L, n); dfr <- max(1L, fr[n] - fr[1])
    vx <- (x[n] - x[1]) / dfr; vy <- (y[n] - y[1]) / dfr
    at <- if (side == "end") n else 1L
    pts <- if (side == "end") (n - k + 1L):n else 1:k
    .(n_win = n, x = mean(x[pts]), y = mean(y[pts]), vx = vx, vy = vy, speed = sqrt(vx^2 + vy^2) * fps,
      len = median(len, na.rm = TRUE), area = median(area, na.rm = TRUE), wid = median(wid, na.rm = TRUE),
      edge = edge[at], omega = any(om %in% TRUE), turn = max(turn, na.rm = TRUE), crowd = near[at])
  }, by = key_id]
}

# ---- pair features ----------------------------------------------------------------------------------------------------
# E, S: descriptor rows aligned with each other (row i of E = end of A, row i of S = start of B); gap in frames.
pair_features <- function(E, S, gap, fps, rp, qp) {
  h <- pmin(pmax(gap, 0), rp$max_pred_frames)
  d_pred <- sqrt((S$x - (E$x + E$vx * h))^2 + (S$y - (E$y + E$vy * h))^2)
  d_raw <- sqrt((S$x - E$x)^2 + (S$y - E$y)^2)
  d <- pmin(d_pred, d_raw)
  edge_reentry <- coalesce(E$edge < qp$edge_margin_um & S$edge < qp$edge_margin_um, FALSE)
  allowed <- fifelse(edge_reentry, rp$edge_base_link_um, rp$base_link_um) + rp$link_speed_um_s * pmax(gap, 0) / fps
  cosang <- (E$vx * S$vx + E$vy * S$vy) / (sqrt(E$vx^2 + E$vy^2) * sqrt(S$vx^2 + S$vy^2))
  heading <- acos(pmin(1, pmax(-1, cosang))) / pi
  heading[E$speed < rp$heading_min_speed_um_s | S$speed < rp$heading_min_speed_um_s | is.na(heading)] <- 0.5
  lr <- function(a, b) { v <- abs(log(b / a)); v[!is.finite(v)] <- NA; coalesce(v, 0.5) }   # 0.5 = unknown, treated as a large difference
  data.table(f_logdist = log1p(d), f_loggap = log(pmax(gap, 1)), f_heading = heading,
             f_speedratio = abs(log((S$speed + 10) / (E$speed + 10))),
             f_dlen = lr(E$len, S$len), f_darea = lr(E$area, S$area), f_dwidth = lr(E$wid, S$wid),
             f_edge = log1p(pmax(coalesce(E$edge, 1e4), 0)), f_turn = coalesce(E$turn, 0), f_omega = as.numeric(E$omega %in% TRUE),
             f_crowd = coalesce(as.numeric(E$crowd), 0),
             dist_um = d, allowed_um = allowed, in_window = d <= allowed, edge_reentry = edge_reentry)
}

# ---- simulated breaks -----------------------------------------------------------------------------------------------
# seg: segment table (recording_id, segment_id = unit, start, end, n_frames, seg_class). F: frames with context.
simulate_breaks <- function(F, seg, rp, qp, lp, fps_of, seed = 1) {
  set.seed(seed)
  w <- rp$vel_window
  long <- seg[seg_class == "worm" & n_frames >= lp$min_train_frames]
  worms <- seg[seg_class == "worm"]
  brk <- rbindlist(lapply(seq_len(nrow(long)), function(i) {
    sg <- long[i]
    fr <- F[recording_id == sg$recording_id & unit == sg$segment_id, .(frame, dist_fov_edge_um, turn7, omega_bend, n_near)]
    fr <- fr[frame >= sg$start + w & frame <= sg$end - w - 1L]
    if (nrow(fr) < 50) return(NULL)
    near_edge <- coalesce(fr$dist_fov_edge_um < qp$edge_margin_um, FALSE)
    hard <- near_edge | fr$turn7 > lp$turn_hard_rad | fr$omega_bend %in% TRUE | fr$n_near > 0
    wt <- 1 + lp$hard_case_weight * hard
    n <- min(lp$breaks_per_track, floor(nrow(fr) / 50))
    e <- sample(fr$frame, n, prob = wt)
    ne <- near_edge[match(e, fr$frame)]
    avail <- sg$end - w + 1L - e
    gmax <- pmin(avail, ifelse(ne, rp$edge_max_gap_frames, rp$max_gap_frames))
    gap <- pmax(1L, as.integer(round(exp(runif(n, 0, log(pmax(gmax, 1)))))))
    data.table(recording_id = sg$recording_id, unit = sg$segment_id, e = e, gap = pmin(gap, gmax), hard = hard[match(e, fr$frame)])
  }))
  brk <- brk[gap >= 1]
  brk[, `:=`(break_id = .I, s = e + gap)]
  # true continuation + every other worm segment fully visible over [s, s + w - 1]
  cand <- worms[brk, on = .(recording_id, start <= s, end >= s), allow.cartesian = TRUE, nomatch = 0L,
                .(break_id, recording_id, cand_unit = x.segment_id, cand_end = x.end)]
  cand <- cand[cand_end >= brk$s[match(break_id, brk$break_id)] + w - 1L]
  cand[, truth := cand_unit == brk$unit[match(break_id, brk$break_id)]]
  list(breaks = brk, cand = cand)
}

# Descriptors + features for a set of (end unit, end frame) x (start unit, start frame) pairs.
# w = window length (frames); offset = how far the windows are moved away from the break (identity cues are measured
# away from the clump, where body size is distorted by the merging / separating worms). Falls back to offset 0 for
# fragments too short for the offset.
features_for <- function(F, P, fps_of, rp, qp, w = rp$vel_window, offset = 0L) {
  desc <- function(side, off) {
    K <- if (side == "end") P[, .(key_id = pair_id, recording_id, unit = end_unit, f = end_f - off)]
         else P[, .(key_id = pair_id, recording_id, unit = start_unit, f = start_f + off)]
    fragment_desc(F, K, side, w, fps_of[[1]])
  }
  both <- function(side) {
    d <- desc(side, offset)
    if (offset > 0) { d0 <- desc(side, 0L); d <- rbind(d[n_win >= w / 2], d0[!key_id %in% d[n_win >= w / 2, key_id]]) }
    d
  }
  E <- both("end"); S <- both("start")
  ok <- intersect(E$key_id, S$key_id)
  E <- E[match(ok, key_id)]; S <- S[match(ok, key_id)]
  P <- P[match(ok, pair_id)]
  fps <- fps_of[P$recording_id]
  cbind(P, pair_features(E, S, P$start_f - P$end_f, fps, rp, qp))
}

training_table <- function(F, seg, rp, qp, lp, fps_of, seed = 1) {
  sb <- simulate_breaks(F, seg, rp, qp, lp, fps_of, seed)
  b <- sb$breaks
  P <- merge(sb$cand, b[, .(break_id, e, s, unit, hard)], by = "break_id")
  P[, `:=`(pair_id = .I, end_unit = unit, end_f = e, start_unit = cand_unit, start_f = s)]
  X <- features_for(F, P[, .(pair_id, recording_id, end_unit, end_f, start_unit, start_f)], fps_of, rp, qp)
  X <- merge(X, P[, .(pair_id, break_id, truth, hard)], by = "pair_id")
  X[, y := as.integer(truth)]
  list(X = X, breaks = b)
}

# Long-gap identity training pairs: same worm at two times far apart vs other worms at the later time.
identity_table <- function(F, seg, rp, qp, lp, fps_of, seed = 2) {
  set.seed(seed)
  w <- rp$vel_window
  long <- seg[seg_class == "worm" & n_frames >= lp$min_identity_frames]
  worms <- seg[seg_class == "worm"]
  pr <- rbindlist(lapply(seq_len(nrow(long)), function(i) {
    sg <- long[i]
    span <- sg$end - sg$start - 2L * lp$identity_window
    if (span < rp$max_gap_frames) return(NULL)
    n <- min(lp$identity_pairs_per_track, 10L)
    gap <- as.integer(round(exp(runif(n, log(rp$max_gap_frames), log(span)))))
    e <- sg$start + lp$identity_window + as.integer(floor(runif(n) * (span - gap)))
    data.table(recording_id = sg$recording_id, unit = sg$segment_id, e = e, gap = gap)
  }))
  pr[, `:=`(break_id = .I, s = e + gap)]
  cand <- worms[pr, on = .(recording_id, start <= s, end >= s), allow.cartesian = TRUE, nomatch = 0L,
                .(break_id, recording_id, cand_unit = x.segment_id, cand_end = x.end)]
  cand <- cand[cand_end >= pr$s[match(break_id, pr$break_id)] + lp$identity_window - 1L]
  P <- merge(cand, pr[, .(break_id, e, s, unit)], by = "break_id")
  P[, `:=`(pair_id = .I, truth = cand_unit == unit)]
  X <- features_for(F, P[, .(pair_id, recording_id, end_unit = unit, end_f = e, start_unit = cand_unit, start_f = s)], fps_of, rp, qp,
                    w = lp$identity_window)
  X <- merge(X, P[, .(pair_id, break_id, truth)], by = "pair_id")
  X[, y := as.integer(truth)]
  X
}

# Ridge-penalised logistic regression on standardised features. Plain glm separates almost perfectly on these data
# (clean simulated breaks are easy), which gives unstable coefficients and over-confident probabilities; a small
# ridge penalty keeps the fit stable. Coefficients are reported per 1 SD of each feature, so they are comparable.
fit_glm <- function(formula, X, ridge = 1) {
  mm <- model.matrix(formula, X)
  y <- model.response(model.frame(formula, X))
  ctr <- c(0, colMeans(mm[, -1, drop = FALSE])); scl <- c(1, apply(mm[, -1, drop = FALSE], 2, sd))
  scl[!is.finite(scl) | scl == 0] <- 1
  Z <- sweep(sweep(mm, 2, ctr), 2, scl, "/")
  pen <- c(0, rep(1, ncol(Z) - 1))
  nll <- function(b) { eta <- drop(Z %*% b); sum(log1p(exp(-abs(eta))) + pmax(eta, 0) - y * eta) + ridge / 2 * sum(pen * b^2) }
  gr <- function(b) { pr <- plogis(drop(Z %*% b)); drop(crossprod(Z, pr - y)) + ridge * pen * b }
  fit <- optim(rep(0, ncol(Z)), nll, gr, method = "BFGS", control = list(maxit = 500))
  structure(list(formula = formula, coef_std = setNames(fit$par, colnames(mm)), center = ctr, scale = scl,
                 n = nrow(Z), n_pos = sum(y)), class = "ridge_logit")
}
predict.ridge_logit <- function(object, newdata, type = "response", ...) {
  mm <- model.matrix(delete.response(terms(object$formula)), newdata)
  Z <- sweep(sweep(mm, 2, object$center), 2, object$scale, "/")
  plogis(drop(Z %*% object$coef_std))
}

# Confidence of the best candidate of each break: p_best / (sum of p over candidates in the window + lambda).
# lambda stands for "the true continuation is not among the candidates".
break_confidence <- function(X, p, lambda, min_p) {
  X <- copy(X)[, p := p]
  X[, .(chosen_truth = if (any(in_window)) truth[in_window][which.max(p[in_window])] else NA,
        p_best = if (any(in_window)) max(p[in_window]) else NA_real_,
        p_sum = sum(p[in_window]), hard = hard[1]), by = break_id][
    , `:=`(confidence = p_best / (p_sum + lambda), linked = !is.na(p_best) & p_best >= min_p)][]
}

fit_lambda <- function(X, p, min_p) {
  f <- function(l) { bc <- break_confidence(X, p, l, min_p)[linked == TRUE]; mean((bc$confidence - bc$chosen_truth)^2) }
  optimize(f, c(0, 5))$minimum
}

calibration_table <- function(bc) {
  bins <- c(0, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 1.0001)
  bc <- bc[linked == TRUE]
  bc[, bin := cut(confidence, bins, right = FALSE, include.lowest = TRUE)]
  bc[, .(n_links = .N, mean_confidence = round(mean(confidence), 3), observed_correct = round(mean(chosen_truth), 3)),
     keyby = bin]
}

# Learn both models; evaluate on held-out recordings (split by genotype); refit on everything.
learn_link_models <- function(F, seg, recs, rp, qp, lp, fps_of) {
  min_p <- rp$min_link_p
  tt <- training_table(F, seg, rp, qp, lp, fps_of, seed = lp$seed)
  X <- tt$X[in_window == TRUE | truth == TRUE]
  idt <- identity_table(F, seg, rp, qp, lp, fps_of, seed = lp$seed + 1L)
  set.seed(lp$seed)
  r <- as.data.table(recs)[recording_id %in% unique(X$recording_id), .(recording_id, genotype)]
  r[, half := sample(rep(1:2, length.out = .N)), by = genotype]
  train_ids <- r[half == 1, recording_id]
  Xtr <- X[recording_id %in% train_ids]; Xte <- X[!recording_id %in% train_ids]
  m_tr <- fit_glm(LM_MOTION_FORMULA, Xtr[in_window == TRUE])
  lam_tr <- fit_lambda(Xtr, predict(m_tr, Xtr, type = "response"), min_p)
  bc_te <- break_confidence(Xte, predict(m_tr, Xte, type = "response"), lam_tr, min_p)
  Itr <- idt[recording_id %in% train_ids]; Ite <- idt[!recording_id %in% train_ids]
  i_tr <- fit_glm(LM_IDENTITY_FORMULA, Itr)
  Ite[, hard := FALSE][, in_window := TRUE]; Itr[, hard := FALSE][, in_window := TRUE]
  lam_id_tr <- fit_lambda(Itr, predict(i_tr, Itr, type = "response"), 0)
  bc_id_te <- break_confidence(Ite, predict(i_tr, Ite, type = "response"), lam_id_tr, 0)
  # final models on all recordings
  motion <- fit_glm(LM_MOTION_FORMULA, X[in_window == TRUE])
  lambda <- fit_lambda(X, predict(motion, X, type = "response"), min_p)
  idt[, hard := FALSE][, in_window := TRUE]
  identity <- fit_glm(LM_IDENTITY_FORMULA, idt)
  lambda_id <- fit_lambda(idt, predict(identity, idt, type = "response"), 0)
  # simple-rule baselines on the same held-out breaks: nearest predicted position / closest body size
  base_te <- Xte[in_window == TRUE, .(nearest_truth = truth[which.min(dist_um)], hard = hard[1]), by = break_id]
  base_id_te <- Ite[, .(closest_truth = truth[which.min(f_dlen + f_darea + f_dwidth)]), by = break_id]
  list(motion = motion, identity = identity, lambda = lambda, lambda_id = lambda_id,
       heldout = bc_te, heldout_identity = bc_id_te, train_recordings = train_ids,
       baseline = base_te, baseline_identity = base_id_te,
       n_heldout = list(breaks = uniqueN(Xte$break_id), recordings = uniqueN(Xte$recording_id),
                        identity_pairs = uniqueN(Ite$break_id), train_recordings = length(train_ids)),
       n = list(tracks = uniqueN(tt$breaks[, .(recording_id, unit)]), breaks = nrow(tt$breaks), hard_breaks = sum(tt$breaks$hard),
                candidates = nrow(X), impostors = sum(!X$truth), true_outside_window = tt$X[truth == TRUE, sum(!in_window)],
                identity_pairs = uniqueN(idt$break_id), identity_candidates = nrow(idt)))
}

# ---- clump matchings ------------------------------------------------------------------------------------------------
# pm: matrix (fragments into the clump x fragments out of it) of identity probabilities (0 = impossible).
# Every partial one-to-one matching is weighted by the product of its link probabilities times lam for each fragment
# left unmatched (the worm left / arrived unseen). Returns the most probable matching and each pair's marginal
# probability (its share of the total weight over all matchings).
enumerate_matchings <- function(pm, lam) {
  ni <- nrow(pm); no <- ncol(pm)
  marg <- matrix(0, ni, no); total <- 0; best_w <- -1; best <- integer(ni)
  rec <- function(i, used, assign, w) {
    if (i > ni) {
      w <- w * lam^(no - sum(used))
      total <<- total + w
      for (k in which(assign > 0)) marg[k, assign[k]] <<- marg[k, assign[k]] + w
      if (w > best_w) { best_w <<- w; best <<- assign }
      return(invisible())
    }
    rec(i + 1L, used, `[<-`(assign, i, 0L), w * lam)                 # fragment i not matched
    for (j in which(!used & pm[i, ] > 0)) rec(i + 1L, `[<-`(used, j, TRUE), `[<-`(assign, i, j), w * pm[i, j])
  }
  rec(1L, rep(FALSE, no), integer(ni), 1)
  list(best = best, marginal = marg / total)
}
