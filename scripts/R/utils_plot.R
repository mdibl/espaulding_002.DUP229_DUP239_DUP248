# Plot helpers: one theme and one fixed categorical order for every QC figure.

suppressPackageStartupMessages(suppressWarnings(library(patchwork)))

# Fixed categorical order (validated reference palette, light mode). Never cycled:
# entities beyond slot 8 are drawn in neutral ink and identified by their direct label.
PAL_CAT <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948")
INK <- "#0b0b0b"; INK_2 <- "#52514e"; INK_MUTED <- "#8f8e88"; GRID <- "#e6e5e0"; SURFACE <- "#fcfcfb"
PAL_STATUS <- c(good = "#1f8a4c", warning = "#c98500", serious = "#d9662b", critical = "#c8352f")
STRAINS <- unlist(CFG$design$strains)
PAL_GENOTYPE <- setNames(PAL_CAT[seq_along(STRAINS)], STRAINS)   # fixed by the order in config design.strains

theme_qc <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(plot.background = element_rect(fill = SURFACE, colour = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
          axis.text = element_text(colour = INK_2), axis.title = element_text(colour = INK_2),
          plot.title = element_text(colour = INK, face = "bold"), plot.subtitle = element_text(colour = INK_2),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0),
          legend.position = "top", legend.justification = "left")
}

# Colour per entity in order of first appearance; slot > 8 -> neutral ink.
entity_colours <- function(ids) {
  ids <- unique(ids)
  cols <- rep(INK_2, length(ids))
  cols[seq_len(min(8, length(ids)))] <- PAL_CAT[seq_len(min(8, length(ids)))]
  setNames(cols, ids)
}

save_plot <- function(p, step, ..., width = CFG$plots$width_in, height = CFG$plots$height_in) {
  path <- out_path(step, ...)
  ggsave(path, p, width = width, height = height, dpi = CFG$plots$dpi, bg = SURFACE)
  invisible(path)
}
