# 4 - STRAIN COMPARISON: every strain in config design.strains, accounting for worms in the same ring / plate not being
#     independent. The first strain in design.strains is the reference (e.g. N2).
#
# Inputs : output/_cache/3_build_dataset/ (worms_summary, worms_frames, recordings_summary)
# Outputs: output/4_genotype_compare/
#   GENOTYPE_REPORT.md         results by metric family (priority / additional / other), the model in plain words,
#                              where the variation sits, caveats
#   strain_summary.csv         one row per metric and strain: n rings, n worms, mean and SD of recording means, median worm
#   genotype_stats.csv         one row per metric: mean per strain, overall strain test (raw p and Holm-adjusted within the
#                              metric family), one-way ANOVA on recording means, n worms / recordings, variance shares
#   genotype_pairs.csv         one row per metric and pair of strains: difference (or ratio, for log-scale metrics) with
#                              95% CI, p (raw and Holm-adjusted within the metric)
#   plots/vs_reference.png     each strain vs the reference, with 95% CI, for the priority and additional metrics
#   plots/genotype_violins.png       priority + additional metrics; one column of dots per recording, colour = day
#   plots/genotype_violins_other.png the other metrics, same layout
#   plots/spread_by_recording.png    within-recording spread (SD) for every recording, by plate and ring
#
# Model per worm-level metric:  metric ~ strain + (1 | plate) + (1 | plate:ring)          (lme4 / lmerTest)
#   plate:ring = the recording (the worms of one ring); plate = round (all rings of a round share a plate).
#   The strain effect is tested against variation between recordings, not against the number of worms. Worms are
#   weighted by tracked time / recording length, so a worm split into several identities does not count as several.
# Recording-level metrics (one value per recording): metric ~ strain + (1 | plate).
# Skewed metrics (activity, wave initiation rate) are analysed as log10, so differences become ratios.
# Tests: overall = F-test of the strain term (does strain matter at all?); pairs = contrasts between two strains from the
#   same model (Satterthwaite df). Holm correction: overall tests within each metric family; pair tests within each metric.

source(file.path(Sys.getenv("WORMLAB_ROOT", "."), "scripts", "R", "utils_ids.R"))
source(proj_path("scripts", "R", "utils_plot.R"))
suppressPackageStartupMessages(suppressWarnings({ library(lme4); library(lmerTest) }))

log_msg("4 strain comparison")
REF <- STRAINS[1]
ws <- read_rds_out(3, "worms_summary.rds")[qc_pass == TRUE & duration_s >= CFG$stats$min_worm_duration_s]
key <- read_rds_out(3, "recordings_summary.rds")[data_status == "present"]
excluded <- key[!genotype %in% STRAINS]
if (nrow(excluded)) log_msg("excluded (strain unknown or not in config design.strains): ",
                            paste(excluded$recording_id, " (", coalesce(excluded$genotype, "NA"), ")", sep = "", collapse = ", "))
key <- key[genotype %in% STRAINS]
ws <- ws[recording_id %in% key$recording_id]
wf <- read_rds_out(3, "worms_frames.rds")[worm_id %in% ws$worm_id]
fps <- median(key$fps, na.rm = TRUE)
strains <- STRAINS[STRAINS %in% key$genotype]
if (!REF %in% strains) stop("Reference strain ", REF, " has no recordings")
rec_len_s <- median(wf[, max(frame), by = recording_id]$V1) / fps

# ---- extra per-worm metrics ------------------------------------------------------------------------------------------
# Speed from centroid displacement over 1 s: robust to centroid jitter and to WormLab's head/tail mix-ups.
setorder(wf, worm_id, frame)
extra <- wf[, {
  ok <- !in_link_gap & !is.na(x_um)
  fr <- frame[ok]; x <- x_um[ok]; y <- y_um[ok]
  j <- match(fr + round(fps), fr)
  om <- omega_bend[ok]; om[is.na(om)] <- FALSE
  .(speed_1s_um_s = median(sqrt((x[j] - x)^2 + (y[j] - y)^2), na.rm = TRUE),
    omega_per_min = sum(om & !shift(om, fill = FALSE)) / (sum(ok) / fps / 60))
}, by = worm_id]
ws <- merge(ws, extra, by = "worm_id")
ws[, weight := duration_s / rec_len_s]

# ---- metrics: family, label, level, scale ------------------------------------------------------------------------------
metrics <- rbindlist(list(
  list("priority",   "mean_activity",                "Activity (body area/min)",                  "worm", TRUE),
  list("priority",   "mean_wave_init_per_min",       "Wave initiation rate (waves/min)",          "worm", TRUE),
  list("priority",   "mean_center_point_speed_um_s", "Center-point speed, signed (um/s)",         "worm", FALSE),
  list("additional", "mean_stretch_per_mm",          "Dynamic amplitude / stretch (/mm)",         "worm", FALSE),
  list("additional", "mean_asymmetry_per_mm",        "Asymmetry (/mm)",                           "worm", FALSE),
  list("additional", "mean_self_contact_mm",         "Self-contact distance (mm)",                "worm", FALSE),
  list("additional", "mean_area_um2",                "Body area (um^2)",                          "worm", FALSE),
  list("additional", "mean_width_um",                "Body width (um)",                           "worm", FALSE),
  list("other",      "speed_1s_um_s",                "Speed (um/s, 1 s windows)",                 "worm", FALSE),
  list("other",      "reversals_per_min",            "Reversals per min",                         "worm", FALSE),
  list("other",      "omega_per_min",                "Omega bends per min",                       "worm", FALSE),
  list("other",      "frac_idle",                    "Fraction of time idle",                     "worm", FALSE),
  list("other",      "mean_length_um",               "Body length (um)",                          "worm", FALSE),
  list("other",      "frac_time_in_contact",         "Fraction of tracked time touching another worm", "worm", FALSE),
  list("other",      "pct_worm_time_touching",       "% worm-time touching (per recording)",      "recording", FALSE),
  list("other",      "pct_worm_time_clumped",        "% worm-time clumped (per recording)",       "recording", FALSE)))
setnames(metrics, c("family", "metric", "label", "level", "log10"))
# drop metrics this dataset does not have (e.g. swimming metrics not exported)
have <- metrics[, mapply(function(m, l) if (l == "worm") m %in% names(ws) && any(!is.na(ws[[m]])) else m %in% names(key), metric, level)]
if (any(!have)) log_msg("metrics not available, skipped: ", paste(metrics$metric[!have], collapse = ", "))
metrics <- metrics[have]
FAMILIES <- c(priority = "Priority metrics", additional = "Additional metrics", other = "Other locomotion and contact metrics")

ws[, `:=`(genotype = factor(genotype, levels = strains), plate_f = factor(plate), recording = factor(recording_id))]
key[, `:=`(genotype = factor(genotype, levels = strains), plate_f = factor(plate))]
pairs <- as.data.table(t(combn(strains, 2)))[, .(versus = V1, strain = V2)]   # strain - versus; reference is always 'versus'

# ---- models ------------------------------------------------------------------------------------------------------------
fit_metric <- function(m, lab, level, lg) {
  if (level == "worm") {
    d <- ws[!is.na(get(m)), .(y_raw = get(m), genotype, plate_f, recording, w = weight)]
  } else {
    d <- key[!is.na(get(m)), .(y_raw = get(m), genotype, plate_f)][, recording := plate_f][, w := 1]
  }
  if (lg) {
    if (any(d$y_raw <= 0)) log_msg(m, ": ", sum(d$y_raw <= 0), " values <= 0 dropped before log10")
    d <- d[y_raw > 0][, y := log10(y_raw)]
  } else d[, y := y_raw]
  fit <- if (level == "worm") suppressMessages(lmer(y ~ genotype + (1 | plate_f) + (1 | recording), data = d, weights = w, REML = TRUE)) else
    suppressMessages(lmer(y ~ genotype + (1 | plate_f), data = d, REML = TRUE))
  rec_means <- if (level == "worm") d[, .(y = weighted.mean(y, w), y_raw = weighted.mean(y_raw, w)), by = .(recording, genotype)] else d[, .(y, y_raw, genotype)]
  vc <- as.data.table(VarCorr(fit))
  v <- function(g) if (g %in% vc$grp) vc[grp == g, vcov] else NA_real_
  tot <- sum(vc$vcov)
  av <- anova(fit)                                    # F-test of the strain term (Satterthwaite)
  fe <- names(fixef(fit))
  pr <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
    L <- setNames(numeric(length(fe)), fe)
    s <- paste0("genotype", pairs$strain[i]); vs <- paste0("genotype", pairs$versus[i])
    if (s %in% fe) L[s] <- 1
    if (vs %in% fe) L[vs] <- -1
    ct <- contest(fit, L, joint = FALSE)
    ci <- ct$Estimate + c(-1, 1) * qt(0.975, ct$df) * ct$`Std. Error`
    data.table(metric = m, label = lab, strain = pairs$strain[i], versus = pairs$versus[i],
               estimate = ct$Estimate, ci_low = ci[1], ci_high = ci[2], df = ct$df, p = ct$`Pr(>|t|)`)
  }))
  pr[, p_holm_within_metric := p.adjust(p, "holm")]
  pr[, scale := if (lg) "log10" else "linear"]
  if (lg) pr[, `:=`(ratio = 10^estimate, ratio_ci_low = 10^ci_low, ratio_ci_high = 10^ci_high)]
  means <- rec_means[, .(mean = mean(y_raw)), keyby = genotype]
  summ <- merge(rec_means[, .(n_recordings = .N, mean_of_recording_means = mean(y_raw), sd_of_recording_means = sd(y_raw)), keyby = genotype],
                d[, .(n_worms = if (level == "worm") .N else NA_integer_, median_worm = if (level == "worm") median(y_raw) else NA_real_), keyby = genotype],
                by = "genotype")
  list(stats = cbind(
         data.table(metric = m, label = lab, level = level, scale = if (lg) "log10" else "linear",
                    n_worms = if (level == "worm") nrow(d) else NA_integer_, n_recordings = nrow(rec_means)),
         as.data.table(setNames(as.list(means$mean), paste0("mean_", means$genotype))),
         data.table(F_strain = av$`F value`, df_num = av$NumDF, df_den = av$DenDF, p_overall = av$`Pr(>F)`,
                    p_recording_means_anova = anova(lm(y ~ genotype, data = rec_means))$`Pr(>F)`[1],
                    singular_fit = isSingular(fit))),
       pairs = pr,
       summary = cbind(data.table(metric = m, label = lab), summ[, .(strain = genotype, n_recordings, n_worms, mean_of_recording_means,
                                                                     sd_of_recording_means, median_worm)]),
       var = data.table(metric = m, share_plates = v("plate_f") / tot,
                        # per-recording metrics have one value per ring, so their residual is ring-to-ring variation
                        share_rings = if (level == "worm") v("recording") / tot else v("Residual") / tot,
                        share_within_ring = if (level == "worm") v("Residual") / tot else NA_real_))
}
fits <- lapply(seq_len(nrow(metrics)), function(i) fit_metric(metrics$metric[i], metrics$label[i], metrics$level[i], metrics$log10[i]))
stats <- rbindlist(lapply(fits, `[[`, "stats"), fill = TRUE)
stats <- merge(metrics[, .(metric, family)], stats, by = "metric", sort = FALSE)
stats[, p_overall_holm := p.adjust(p_overall, "holm"), by = family]
stats <- merge(stats, rbindlist(lapply(fits, `[[`, "var")), by = "metric", sort = FALSE)
setcolorder(stats, c("family", "metric", "label", "level", "scale", "n_worms", "n_recordings", paste0("mean_", strains), "F_strain",
                     "df_num", "df_den", "p_overall", "p_overall_holm", "p_recording_means_anova"))
prs <- rbindlist(lapply(fits, `[[`, "pairs"), fill = TRUE)
prs <- merge(metrics[, .(metric, family)], prs, by = "metric", sort = FALSE)
prs[, `:=`(comparison = paste(strain, "-", versus), vs_reference = versus == REF)]
setcolorder(prs, c("family", "metric", "label", "comparison", "strain", "versus", "vs_reference", "scale"))
summ <- merge(metrics[, .(metric, family)], rbindlist(lapply(fits, `[[`, "summary")), by = "metric", sort = FALSE)
setcolorder(summ, c("family", "metric", "label", "strain"))
sig3 <- function(d) { num <- names(d)[vapply(d, is.numeric, logical(1))]; copy(d)[, (num) := lapply(.SD, signif, 3), .SDcols = num] }
write_table(sig3(stats), 4, "genotype_stats.csv")
write_table(sig3(prs), 4, "genotype_pairs.csv")
write_table(sig3(summ), 4, "strain_summary.csv")

# ---- each strain vs reference ------------------------------------------------------------------------------------------
fp <- prs[vs_reference == TRUE & family %in% c("priority", "additional")]
fp[, `:=`(x = fifelse(scale == "log10", ratio, estimate), lo = fifelse(scale == "log10", ratio_ci_low, ci_low),
          hi = fifelse(scale == "log10", ratio_ci_high, ci_high), null = fifelse(scale == "log10", 1, 0))]
fp[, panel := factor(fifelse(scale == "log10", paste0(label, "\nratio to ", REF), paste0(label, "\ndifference from ", REF)),
                     levels = unique(fifelse(scale == "log10", paste0(label, "\nratio to ", REF), paste0(label, "\ndifference from ", REF))))]
fp[, strain := factor(strain, levels = rev(strains))]
fp[, sig := fifelse(p_holm_within_metric < 0.05, "Holm p < 0.05", "not significant")]
if (nrow(fp)) {
  p0 <- ggplot(fp, aes(x, strain)) +
    geom_vline(aes(xintercept = null), colour = INK_MUTED, linetype = 2) +
    geom_errorbar(aes(xmin = lo, xmax = hi, colour = strain), width = 0.25, linewidth = 0.7, orientation = "y") +
    geom_point(aes(colour = strain, shape = sig), size = 2.8) +
    facet_wrap(~panel, scales = "free_x", ncol = 4) +
    scale_colour_manual(values = PAL_GENOTYPE, guide = "none") + scale_shape_manual(values = c(`Holm p < 0.05` = 16, `not significant` = 1), name = NULL) +
    labs(title = sprintf("Each strain vs %s", REF),
         subtitle = sprintf("Mixed-model estimate with 95%% CI. Dashed line = no difference from %s. Activity and wave initiation rate: ratio (log scale analysis).", REF),
         x = NULL, y = NULL) +
    theme_qc(10) + theme(strip.text = element_text(size = 8.5, face = "plain"))
  save_plot(p0, 4, "plots", "vs_reference.png", width = 14, height = 2.2 + 2.6 * ceiling(uniqueN(fp$panel) / 4))
}

# ---- violins: one column of dots per recording, coloured by day -------------------------------------------------------
day_cols <- entity_colours(sort(unique(key$day)))
rec_pos <- key[order(genotype, plate, ring), .(recording_id, genotype, plate, ring, day)]
rec_pos[, x := as.numeric(genotype) * 10 + if (.N > 1) seq(-3.8, 3.8, length.out = .N) else 0, by = genotype]
rec_pos[, rec_lab := sprintf("P%d·R%d", plate, ring)]
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
stats[, strip := sprintf("%s\nstrain overall: %s (Holm %s)", label, fmt_p(p_overall), sub("p ", "", fmt_p(p_overall_holm)))]
lvl <- setNames(stats$strip, stats$metric)
dots_all <- rbind(
  melt(ws, id.vars = c("worm_id", "recording_id", "genotype", "weight"), measure.vars = metrics[level == "worm", metric], variable.name = "metric", value.name = "y"),
  melt(key, id.vars = c("recording_id", "genotype"), measure.vars = metrics[level == "recording", metric], variable.name = "metric", value.name = "y")[, `:=`(worm_id = NA_character_, weight = 1)])
dots_all <- merge(dots_all[!is.na(y)], rec_pos[, .(recording_id, x, plate, ring, day)], by = "recording_id")
dots_all[, panel := factor(lvl[as.character(metric)], levels = lvl)]
set.seed(1)
dots_all[, xj := x + runif(.N, -0.25, 0.25) * !is.na(worm_id)]
violin_plot <- function(ms, title, file) {
  dots <- dots_all[metric %in% ms]
  if (!nrow(dots)) return(invisible())
  means <- dots[!is.na(worm_id), .(y = weighted.mean(y, weight)), by = .(recording_id, panel, x, day)]
  p <- ggplot() +
    geom_violin(data = copy(dots)[, xv := as.numeric(genotype) * 10], aes(xv, y, group = genotype), fill = GRID, colour = NA,
                width = 9, scale = "width", trim = TRUE) +
    geom_point(data = dots, aes(xj, y, colour = factor(day)), size = 1.2, alpha = 0.85) +
    geom_point(data = means, aes(x, y, fill = factor(day)), shape = 23, size = 2.6, colour = INK, stroke = 0.5) +
    facet_wrap(~panel, scales = "free_y", ncol = 4, drop = TRUE) +
    scale_x_continuous(breaks = rec_pos$x, labels = rec_pos$rec_lab,
                       sec.axis = dup_axis(breaks = seq_along(strains) * 10, labels = strains, name = NULL)) +
    scale_colour_manual(values = day_cols, name = "Day") + scale_fill_manual(values = day_cols, name = "Day") +
    labs(title = title,
         caption = "One column per recording (P = plate, R = ring); dots = worms (per-recording panels: one dot per recording); diamonds = recording means; grey violin = all worms of a strain.\nOverall strain test from mixed models with plate and ring random effects; worms weighted by tracked time. Holm within the metric family. Pairwise differences: genotype_pairs.csv.",
         x = NULL, y = NULL) +
    theme_qc(10) + theme(strip.text = element_text(size = 8.5, face = "plain"), axis.text.x = element_text(angle = 90, vjust = 0.5, size = 5.5),
                         axis.text.x.top = element_text(angle = 0, size = 10, face = "bold", colour = INK),
                         plot.caption = element_text(colour = INK_2, hjust = 0), panel.grid.major.x = element_blank())
  save_plot(p, 4, "plots", file, width = 8 + 0.45 * nrow(rec_pos), height = 2 + 4 * ceiling(uniqueN(dots$panel) / 4))
}
violin_plot(metrics[family != "other", metric], sprintf("Priority and additional metrics: %s", paste(strains, collapse = " vs ")), "genotype_violins.png")
violin_plot(metrics[family == "other", metric], sprintf("Other metrics: %s", paste(strains, collapse = " vs ")), "genotype_violins_other.png")

# ---- spread per recording ------------------------------------------------------------------------------------------------
wsd <- function(y, w) { m <- weighted.mean(y, w); sqrt(sum(w * (y - m)^2) / sum(w)) }
spread <- dots_all[!is.na(worm_id), .(sd = wsd(y, weight), n = .N), by = .(recording_id, panel, plate, ring)]
spread <- merge(spread, key[, .(recording_id, genotype)], by = "recording_id")
p2 <- ggplot(spread, aes(factor(plate), sd)) +
  geom_point(aes(colour = genotype, shape = factor(ring)), size = 2.6, position = position_dodge(width = 0.5)) +
  facet_wrap(~panel, scales = "free_y", ncol = 4, labeller = labeller(panel = function(x) sub("\n.*", "", x))) +
  scale_colour_manual(values = PAL_GENOTYPE) + scale_shape_manual(values = c(`1` = 16, `2` = 15, `3` = 17, `4` = 18), name = "Ring") +
  labs(title = "Spread of worms within each recording", subtitle = "Standard deviation across the worms of one ring (tracked-time weighted)",
       x = "Plate (round)", y = "SD within recording", colour = NULL) +
  theme_qc(10)
save_plot(p2, 4, "plots", "spread_by_recording.png", width = 15, height = 2 + 2.6 * ceiling(uniqueN(spread$panel) / 4))

# ---- GENOTYPE_REPORT.md ------------------------------------------------------------------------------------------------
fmt_tbl <- function(df) { df <- as.data.frame(df)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(df))),
    apply(df, 1, function(r) paste0("| ", paste(ifelse(is.na(r), "-", trimws(r)), collapse = " | "), " |"))) }
pct <- function(x) ifelse(is.na(x), "-", sprintf("%.0f%%", 100 * x))
s3 <- function(x) trimws(formatC(signif(x, 3), format = "fg", digits = 3, flag = "#") |> sub(pattern = "\\.$", replacement = ""))   # 3 significant digits, never scientific
n_rings <- key[, .N, keyby = genotype]
n_rings_txt <- paste(sprintf("%s %d", n_rings$genotype, n_rings$N), collapse = ", ")
pf <- function(p) ifelse(p < 0.001, "<0.001", as.character(signif(p, 2)))

# per family: strain means + overall test, then each strain vs reference
family_section <- function(fam) {
  st <- stats[family == fam]
  if (!nrow(st)) return(NULL)
  res <- st[, c(list(metric = label), setNames(lapply(paste0("mean_", strains), function(c) s3(get(c))), strains),
                list(`p (strain overall)` = pf(p_overall), `p (Holm)` = pf(p_overall_holm),
                     `p (ANOVA on recording means)` = pf(p_recording_means_anova)))]
  vr <- prs[family == fam & vs_reference == TRUE]
  vr[, cell := fifelse(scale == "log10",
                       sprintf("×%s [%s, %s]; p %s", signif(ratio, 3), signif(ratio_ci_low, 3), signif(ratio_ci_high, 3), pf(p_holm_within_metric)),
                       sprintf("%s [%s, %s]; p %s", signif(estimate, 2), signif(ci_low, 2), signif(ci_high, 2), pf(p_holm_within_metric)))]
  rr <- dcast(vr, metric + label ~ strain, value.var = "cell")[match(st$metric, metric)][, metric := NULL]
  setnames(rr, "label", "metric")
  setcolorder(rr, c("metric", intersect(strains[-1], names(rr))))
  oth <- prs[family == fam & vs_reference == FALSE & p_holm_within_metric < 0.05]
  oth[, txt := fifelse(scale == "log10", sprintf("×%s [%s, %s]", signif(ratio, 3), signif(ratio_ci_low, 3), signif(ratio_ci_high, 3)),
                       sprintf("%s [%s, %s]", signif(estimate, 2), signif(ci_low, 2), signif(ci_high, 2)))]
  c(sprintf("## %s", FAMILIES[[fam]]), "",
    "**Mean per strain** (average of recording means) **and the overall strain test**", "", fmt_tbl(res), "",
    sprintf("**Each strain vs %s** (estimate [95%% CI]; p Holm-corrected within the metric)", REF), "", fmt_tbl(rr), "",
    "Differences between the other strains (Holm p < 0.05):",
    if (nrow(oth)) paste0("- ", oth$label, ": ", oth$comparison, " = ", oth$txt, ", p ", pf(oth$p_holm_within_metric)) else "- none", "")
}
vsp <- stats[metric == "speed_1s_um_s"]
wdf <- prs[vs_reference == TRUE & metric %in% metrics[level == "worm", metric]]
zero_lvl <- function(sp, sr, sing) { z <- c(if (!is.na(sp) && sp < 0.005) "plates", if (!is.na(sr) && sr < 0.005) "rings")
  if (!sing) "" else if (length(z)) paste("singular: no detectable variation between", paste(z, collapse = " or ")) else "singular: a variance is ~0" }
vs <- stats[, .(metric = label, `between plates` = pct(share_plates), `between rings on a plate` = pct(share_rings),
                `between worms in a ring` = pct(share_within_ring), `model fit flag` = mapply(zero_lvl, share_plates, share_rings, singular_fit))]
act <- prs[metric == "mean_activity" & vs_reference == TRUE][order(p)][1]

md <- c(
  "# Step 4 - Strain comparison report", "",
  sprintf("Generated %s by `scripts/4_genotype_compare.R`. %d worms (QC pass, tracked >= %d s) from %d recordings on %d plates. Rings per strain: %s. Reference strain: **%s**.",
          format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(ws), CFG$stats$min_worm_duration_s, nrow(key), uniqueN(key$plate), n_rings_txt, REF),
  if (nrow(excluded)) sprintf("Excluded because the strain is unknown or not listed in `config.yml` (`design.strains`): %s.",
                              paste(excluded$recording_id, collapse = ", ")) else NULL, "",
  "## How to read the tables",
  "- **Strain columns**: the plain average for each strain, taken over recording means (each ring counts once). `strain_summary.csv` adds the SD across rings, the median worm and the counts.",
  "- **p (strain overall)**: one test per metric of whether the strains differ at all (an F-test from the mixed model below). It does not say which strains differ; the vs-reference table does.",
  "- **p (Holm)**: the overall p corrected for the number of metrics in the same family (priority, additional, other).",
  sprintf("- **Each strain vs %s**: the mixed-model difference (strain minus %s) with its **95%% confidence interval** (the range of true differences consistent with these data). If the interval excludes 0, the uncorrected p is below 0.05. The p shown is Holm-corrected for all %d pairs of strains in that metric (the same job as Tukey's test in a one-way ANOVA).", REF, REF, nrow(pairs)),
  "- **Activity and wave initiation rate** are skewed, so they are analysed on a log scale (as in the earlier JMP analysis). Their comparison is a **ratio**: ×1.2 means 20% higher than the reference.",
  if (nrow(act) && !is.na(act$ratio)) sprintf("  Example: activity %s vs %s = ×%s [%s, %s] means %s's activity is between %s and %s times %s's.",
                                               act$strain, REF, signif(act$ratio, 3), signif(act$ratio_ci_low, 3), signif(act$ratio_ci_high, 3),
                                               act$strain, signif(act$ratio_ci_low, 3), signif(act$ratio_ci_high, 3), REF) else NULL,
  "- **p (ANOVA on recording means)**: a deliberately simple cross-check, described below.", "",
  "`plots/vs_reference.png` shows each strain vs the reference for the priority and additional metrics.", "",
  family_section("priority"),
  "**Center-point speed is signed**: WormLab counts movement tail-first as negative, so the mean reflects how much a strain moves backwards as well as how fast. It depends on WormLab's head/tail call, which is often wrong until direction is corrected by hand in WormLab; treat it as provisional until the repaired re-export is analysed. Unsigned speed is under Other metrics.", "",
  family_section("additional"),
  family_section("other"),
  "## How the comparison is made",
  sprintf("- The worms in one ring share that ring's conditions, and the %d rings of a plate share the plate, so worms are not independent. Each metric is fitted with a linear mixed model: `metric ~ strain + (1 | plate) + (1 | ring within plate)`. The two random terms let every plate and every ring have its own baseline; strain differences are then judged against how much rings differ from each other, not against the number of worms.", CFG$design$n_rings),
  "- Each worm contributes one value per metric: the mean over all the frames in which it was tracked on its own.",
  "- Plates imaged on the same day are not given an extra day term: with few days it would usually be estimated as zero, and any day effect is already absorbed by the plate term.",
  sprintf("- Each worm is weighted by its tracked time / %.0f s (one recording), so a worm whose track was split into two identities does not count as two worms.", rec_len_s),
  "- Per-recording metrics (the last two rows of Other) have one value per ring and use `metric ~ strain + (1 | plate)`.",
  "- Two levels of multiple-testing correction: the overall test is Holm-corrected within each metric family; pairwise differences are Holm-corrected within each metric. The priority family is small on purpose, so its results lose little to correction.",
  "- The ANOVA on recording means is the simplest analysis that is certainly independent (one number per ring); it should broadly agree with the model.", "",
  "## Where the variation sits",
  "After the strain differences are accounted for, worms still differ from each other. The model splits that leftover variation (variance) into three parts. Each row adds up to 100%.",
  "- **between plates**: whole plates differ. All rings on a plate were imaged in the same round, so this captures round, day and plate effects.",
  "- **between rings on a plate**: one ring differs from the others on its plate, beyond its strain. This captures ring-level conditions, such as the food patch or the worms that happened to be picked.",
  "- **between worms in a ring**: the worms of one ring differ from each other. This is individual variation plus measurement noise.", "",
  fmt_tbl(vs), "",
  "**How to read it.**",
  if (nrow(vsp)) sprintf("- Example: for speed, %s of the leftover variation is between plates, %s between rings and %s between worms.", pct(vsp$share_plates), pct(vsp$share_rings), pct(vsp$share_within_ring)) else NULL,
  sprintf("- **Why it matters.** The larger the plate and ring shares, the more the worms of a ring behave like one measurement rather than several. The real sample size then sits closer to the number of rings (%d) than to the number of worms (%d). The model already accounts for this: the `df` column of `genotype_pairs.csv` shows it (median %.0f for worm metrics, against %d worms).",
          nrow(key), nrow(ws), median(wdf$df), nrow(ws)),
  { z <- unique(wdf[df > 2 * nrow(key), .(label, df = round(df))], by = "label")
    if (nrow(z)) sprintf("- **Exception: %s** (df about %s). Here the model found no plate or ring variation, so it treats the worms as independent. Its p-values are therefore the least conservative in the tables; the ANOVA on recording means is the safer reading.",
                         paste(z$label, collapse = "; "), paste(z$df, collapse = "; ")) else character(0) },
  "- **A large plate share** means the rounds differ. This is worth checking against the metadata: imaging day, worm age, temperature.",
  "- **Per-recording metrics** have one value per ring. They have no within-ring part, so ring-to-ring variation fills the rest.",
  sprintf("- **Treat the shares as rough.** They come from only %d plates and %d rings.", uniqueN(key$plate), nrow(key)),
  "- **Model fit flag (`singular_fit` in the CSV).** Sometimes the model estimates one of these variances as exactly zero. This is called a *singular fit*. It means the data show no detectable extra variation at that level, beyond what the other levels already explain. This is common with few plates and is not an error; the strain estimates are still valid.", "",
  "## Files",
  "- `strain_summary.csv`: per metric and strain: `n_recordings`, `n_worms`, `mean_of_recording_means`, `sd_of_recording_means` (spread between rings), `median_worm`.",
  "- `genotype_stats.csv`: per metric: `family`, `scale` (`log10` or `linear`), `n_worms`, `n_recordings`, `mean_<strain>`, `F_strain`, `df_num`, `df_den`, `p_overall`, `p_overall_holm`, `p_recording_means_anova`, `singular_fit`, `share_plates`, `share_rings`, `share_within_ring` (variance shares, 0-1).",
  "- `genotype_pairs.csv`: per metric and pair: `comparison` (`strain - versus`), `vs_reference`, `scale`; `estimate`, `ci_low`, `ci_high` (model difference, on the log10 scale for log metrics); `ratio`, `ratio_ci_low`, `ratio_ci_high` (log metrics only); `df` (Satterthwaite); `p`, `p_holm_within_metric`.",
  "- `plots/vs_reference.png`; `plots/genotype_violins.png` (priority + additional) and `plots/genotype_violins_other.png`: one column of dots per recording (P = plate, R = ring), dot colour = imaging day, diamond = recording mean; `plots/spread_by_recording.png`.", "",
  "## Caveats",
  sprintf("- Rings per strain: %s. Power depends on the number of rings, so comparisons involving the strain with the fewest rings have the widest confidence intervals.", n_rings_txt),
  "- Behaviour is only measured while a worm is tracked on its own; time in clumps contributes nothing to any metric.",
  "- WormLab's swimming metrics (activity, wave initiation rate, stretch, asymmetry, self-contact) are calculated by WormLab from the body outline in each frame; they are used as exported, averaged per worm.",
  "- Signed center-point speed and WormLab's forward/reverse fractions depend on head/tail, which WormLab often swaps. Unsigned speed (1 s windows) does not.", "")
writeLines(md, out_path(4, "GENOTYPE_REPORT.md"))

print(sig3(stats)[, c("family", "metric", "n_worms", "n_recordings", paste0("mean_", strains), "p_overall", "p_overall_holm"), with = FALSE])
log_msg("4 done")
