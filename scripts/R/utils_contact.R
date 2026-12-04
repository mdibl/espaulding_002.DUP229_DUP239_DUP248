# Contact helpers: midline-to-midline distance, midline crossing, bout calling.

# Minimum distance between two 17-point midlines, vectorised over rows.
# A, B: lists with x and y matrices (n_rows x n_points) for worm a and worm b.
min_midline_dist <- function(A, B) {
  d2 <- rep(Inf, nrow(A$x))
  for (i in seq_len(ncol(A$x))) for (j in seq_len(ncol(B$x))) {
    d2 <- pmin(d2, (A$x[, i] - B$x[, j])^2 + (A$y[, i] - B$y[, j])^2, na.rm = TRUE)
  }
  sqrt(d2)
}

# TRUE where any segment of midline A properly intersects any segment of midline B (vectorised over rows).
midlines_cross <- function(A, B) {
  orient <- function(px, py, qx, qy, rx, ry) sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
  out <- rep(FALSE, nrow(A$x))
  na <- ncol(A$x); nb <- ncol(B$x)
  for (i in seq_len(na - 1)) for (j in seq_len(nb - 1)) {
    p1x <- A$x[, i]; p1y <- A$y[, i]; p2x <- A$x[, i + 1]; p2y <- A$y[, i + 1]
    q1x <- B$x[, j]; q1y <- B$y[, j]; q2x <- B$x[, j + 1]; q2y <- B$y[, j + 1]
    hit <- orient(p1x, p1y, p2x, p2y, q1x, q1y) * orient(p1x, p1y, p2x, p2y, q2x, q2y) < 0 &
           orient(q1x, q1y, q2x, q2y, p1x, p1y) * orient(q1x, q1y, q2x, q2y, p2x, p2y) < 0
    out <- out | coalesce(hit, FALSE)
  }
  out
}

# Bouts from a logical per-frame series (frames sorted): gaps <= merge_gap are bridged, bouts < min_len dropped.
call_bouts <- function(frame, flag, merge_gap, min_len) {
  f <- frame[flag]
  if (!length(f)) return(data.table(bout = integer(), start = integer(), end = integer()))
  b <- cumsum(c(1L, diff(f) > merge_gap + 1L))
  out <- data.table(bout = b, frame = f)[, .(start = min(frame), end = max(frame)), by = bout]
  out[end - start + 1L >= min_len]
}
