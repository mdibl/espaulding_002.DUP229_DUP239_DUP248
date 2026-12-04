# Readers for WormLab CSV exports.
#
# Every export starts with a preamble:
#   line 1  "Worm Data","<metric title> (<unit>)"
#   line 2  "Sequence","<video name>"
#   line 3  (blank)
# followed by one of five layouts (detected from the header line, never from the filename):
#   A       worm-per-column      ,,"Track" / Frame,Time,"1 ","2 ",...           (Length, Speed, Mobility, ...)
#   A_xy    worm-per-column x/y  ,,"Track" / Frame,Time,"1 x","1 y",...        (Position)
#   A_shift Direction            "Time","1",...  but rows are frame,time,t1..tn,""  (header missing Frame column)
#   B       one file per track   ,"Worm N" | ,"Track N" / Frame,Time,"1","2",... or "1 x","1 y",...
#   C       summary              "Track",1,2,...  or  "","1","2",...  rows = statistic
# Rows of A layouts are ragged: trailing empty cells are dropped, so they are padded to header width.

read_preamble <- function(path, n = 8) {
  con <- file(path, encoding = "UTF-8-BOM")
  on.exit(close(con))
  lines <- readLines(con, n = n, warn = FALSE)
  bom <- identical(readBin(path, "raw", 3), as.raw(c(0xef, 0xbb, 0xbf)))
  title <- str_match(lines[1], '^"Worm Data","(.*)"\\s*$')[, 2]
  unit <- str_match(title, "\\(([^()]*)\\)(?: of .*)?$")[, 2]
  seq_name <- str_match(lines[2], '^"Sequence","(.*)"\\s*$')[, 2]
  hdr_idx <- which(str_detect(lines, '^"?(Frame|Time|Track)"?,|^"",'))[1]
  list(lines = lines, bom = bom, title = title, unit = unit, sequence = seq_name, hdr_idx = hdr_idx)
}

split_csv_line <- function(x) {
  f <- scan(text = x, what = "character", sep = ",", quote = '"', quiet = TRUE, na.strings = character(0))
  str_trim(f)
}

detect_layout <- function(pre) {
  h <- pre$lines[pre$hdr_idx]
  above <- if (pre$hdr_idx > 1) pre$lines[pre$hdr_idx - 1] else ""
  if (str_detect(h, '^"?Time"?,')) return("A_shift")
  if (str_detect(h, '^"?Track"?,|^"",')) return("C")
  if (str_detect(h, '^"?Frame"?,')) {
    if (str_detect(above, '"(Worm|Track) [0-9]+"')) return("B")
    if (str_detect(h, '" ?[0-9]+ x"')) return("A_xy")
    return("A")
  }
  NA_character_
}

# Read one export -> list(meta = <list>, layout = <chr>, data = <data.table, wide, cleaned names>)
read_wormlab <- function(path) {
  pre <- read_preamble(path)
  if (is.na(pre$hdr_idx)) stop("No header line found in ", path)
  layout <- detect_layout(pre)
  hdr <- split_csv_line(pre$lines[pre$hdr_idx])
  ncol_hdr <- length(hdr)
  n_fill <- if (layout == "A_shift") ncol_hdr + 2L else ncol_hdr

  dt <- data.table::fread(path, skip = pre$hdr_idx, header = FALSE, sep = ",", fill = n_fill,
                          na.strings = c("", "NA"), encoding = "UTF-8", showProgress = FALSE,
                          colClasses = if (layout == "C") "character" else NULL)
  # count ragged rows (fewer fields than the header) before padding hides them
  n_ragged <- NA_integer_
  if (layout %in% c("A", "A_xy", "B")) {
    raw_lines <- readLines(path, warn = FALSE)[-(1:pre$hdr_idx)]
    raw_lines <- raw_lines[nzchar(raw_lines)]
    n_ragged <- sum(str_count(raw_lines, ",") + 1L < ncol_hdr)
  }
  if (ncol(dt) < n_fill) for (k in (ncol(dt) + 1):n_fill) dt[, (paste0("V", k)) := NA]

  if (layout == "A") {
    tracks <- as.integer(hdr[-(1:2)])
    setnames(dt, seq_len(ncol_hdr), c("frame", "time", paste0("t", tracks)))
  } else if (layout == "A_xy") {
    tr <- str_match(hdr[-(1:2)], "^([0-9]+) ([xy])$")
    tracks <- unique(as.integer(tr[, 2]))
    setnames(dt, seq_len(ncol_hdr), c("frame", "time", paste0(tr[, 3], "_t", tr[, 2])))
  } else if (layout == "A_shift") {
    tracks <- as.integer(hdr[-1])
    setnames(dt, seq_len(ncol_hdr + 1L), c("frame", "time", paste0("t", tracks)))
  } else if (layout == "B") {
    tracks <- as.integer(str_match(pre$lines[pre$hdr_idx - 1], "(?:Worm|Track) ([0-9]+)")[, 2])
    pts <- hdr[-(1:2)]
    nm <- if (any(str_detect(pts, " [xy]$"))) {
      m <- str_match(pts, "^([0-9]+) ([xy])$"); paste0(m[, 3], "_p", m[, 2])
    } else paste0("p", pts)
    setnames(dt, seq_len(ncol_hdr), c("frame", "time", nm))
  } else if (layout == "C") {
    tracks <- as.integer(hdr[-1])
    setnames(dt, seq_len(ncol_hdr), c("stat", paste0("t", tracks)))
  }
  keep <- names(dt)[!str_detect(names(dt), "^V[0-9]+$")]
  dt <- dt[, ..keep]
  if (layout != "C") dt <- dt[!is.na(frame)]
  if ("frame" %in% names(dt)) dt[, frame := as.integer(frame)]
  if ("time" %in% names(dt)) dt[, time := as.numeric(time)]

  list(meta = list(path = path, file_name = basename(path), title = pre$title, unit = pre$unit,
                   sequence = pre$sequence, bom = pre$bom, header_line = pre$hdr_idx,
                   n_header_cols = ncol_hdr, n_ragged = n_ragged),
       layout = layout, tracks = tracks, data = dt)
}

# Wide worm-per-column table -> long (frame, time, track, value); NA cells dropped.
long_from_A <- function(dt, value_name = "value") {
  cols <- grep("^t[0-9]+$", names(dt), value = TRUE)
  if (!length(cols)) return(data.table(frame = integer(), time = numeric(), track = integer()))
  # columns can be mixed character/numeric: keep each metric homogeneous
  if (any(vapply(dt[, ..cols], is.character, logical(1)))) dt[, (cols) := lapply(.SD, as.character), .SDcols = cols]
  m <- melt(dt, id.vars = c("frame", "time"), measure.vars = cols, variable.name = "track",
            value.name = value_name, na.rm = TRUE)
  m[, track := as.integer(sub("^t", "", track))]
  m[]
}

long_from_Axy <- function(dt) {
  xs <- grep("^x_t", names(dt), value = TRUE)
  out <- rbindlist(lapply(xs, function(xc) {
    tr <- as.integer(sub("^x_t", "", xc))
    yc <- paste0("y_t", tr)
    d <- dt[, .(frame, time, x = as.numeric(get(xc)), y = as.numeric(get(yc)))]
    d[, track := tr]
    d[!is.na(x) & !is.na(y)]
  }))
  out[]
}

# Summary layout C -> long (track, stat, value_chr, value)
long_from_C <- function(dt) {
  m <- melt(dt, id.vars = "stat", variable.name = "track", value.name = "value_chr", variable.factor = FALSE)
  m[, track := as.integer(sub("^t", "", track))]
  m[, value := suppressWarnings(as.numeric(value_chr))]
  m[]
}
