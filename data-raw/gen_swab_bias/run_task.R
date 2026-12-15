# Run one (or more) fits of the generation time x swabbing interval study.
#
# Usage (from anywhere):
#   Rscript data-raw/gen_swab_bias/run_task.R 17         # task 17
#   Rscript data-raw/gen_swab_bias/run_task.R 1 2 3      # several tasks
#   Rscript data-raw/gen_swab_bias/run_task.R all        # every task, sequentially
#   Rscript data-raw/gen_swab_bias/run_task.R --n-tasks  # print number of tasks
#   SLURM: task id taken from $SLURM_ARRAY_TASK_ID when no argument is given.
#   Smoke test: GSB_QUICK=1 Rscript data-raw/gen_swab_bias/run_task.R 1
#
# Finished tasks are skipped, so a failed array can simply be resubmitted.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  "data-raw/gen_swab_bias"
}
options(gsb_dir = script_dir)
source(file.path(script_dir, "setup.R"))

cfg <- gsb_config()
n_tasks <- nrow(gsb_tasks(cfg))
args <- commandArgs(trailingOnly = TRUE)

if (identical(args, "--n-tasks")) {
  cat(n_tasks, "\n")
  quit(save = "no")
}

task_ids <- if (identical(args, "all")) {
  seq_len(n_tasks)
} else if (length(args) > 0) {
  as.integer(args)
} else {
  as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", NA))
}
if (anyNA(task_ids)) {
  stop("Give task id(s) as arguments, 'all', or set SLURM_ARRAY_TASK_ID.")
}

for (id in task_ids) {
  run_one_task(id, cfg)
}
