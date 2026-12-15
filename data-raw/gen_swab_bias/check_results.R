# Quick look at finished tasks: what ran, how long it took, and any failures.
#
#   Rscript data-raw/gen_swab_bias/check_results.R            # full study
#   GSB_QUICK=1 Rscript data-raw/gen_swab_bias/check_results.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  "data-raw/gen_swab_bias"
}
options(gsb_dir = script_dir)
source(file.path(script_dir, "setup.R"))

cfg <- gsb_config()
files <- list.files(cfg$out_dir, pattern = "^task_\\d+\\.rds$", full.names = TRUE)
cat(sprintf("%d / %d task files in %s\n\n", length(files), nrow(gsb_tasks(cfg)), cfg$out_dir))
if (length(files) == 0) {
  quit(save = "no")
}

res <- bind_rows(lapply(files, readRDS))

# Results written by the old version of the script when a fit failed.
if ("error" %in% names(res) && any(!is.na(res$error))) {
  failed <- distinct(filter(res, !is.na(error)), task_id, error)
  cat("FAILED fits (delete these files and resubmit):\n")
  for (i in seq_len(nrow(failed))) {
    cat(sprintf("  task %d: %s\n", failed$task_id[i], failed$error[i]))
  }
  cat("\n")
  res <- filter(res, is.na(error))
}

if (nrow(res) > 0) {
  cols <- c(
    "task_id", "gen_time", "swab_interval", "fit_mode", "variable",
    "median", "truth", "ratio", "q2.5", "q97.5", "rhat", "ess_bulk", "runtime_min"
  )
  print(as.data.frame(res[, cols]), digits = 3, row.names = FALSE)
}
