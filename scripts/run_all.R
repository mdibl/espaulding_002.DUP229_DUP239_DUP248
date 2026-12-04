# Run the pipeline. Usage, from the project root:
#   Rscript scripts/run_all.R      run all 4 steps
#   Rscript scripts/run_all.R 2    start at step 2 (reuses step 1's cache; e.g. after changing repair settings)
# Raw data folders are only read; each step writes only to output/<step>/. Logs go to output/logs/.

steps <- c("1_ingest.R", "2_track_repair.R", "3_build_dataset.R", "4_genotype_compare.R")
args <- commandArgs(trailingOnly = TRUE)
from <- if (length(args)) as.integer(args[1]) else 1L
stopifnot(from %in% seq_along(steps))

dir.create(file.path("output", "logs"), recursive = TRUE, showWarnings = FALSE)
log_file <- file.path("output", "logs", format(Sys.time(), "run_%Y%m%d_%H%M%S.log"))
con <- file(log_file, open = "wt")
sink(con, split = TRUE)
sink(con, type = "message")
on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)

for (s in steps[from:length(steps)]) {
  t0 <- Sys.time()
  message("==== ", s)
  sys.source(file.path("scripts", s), envir = new.env(parent = globalenv()))
  message(sprintf("==== %s finished in %.1f s", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
message("All steps complete. Log: ", log_file)
