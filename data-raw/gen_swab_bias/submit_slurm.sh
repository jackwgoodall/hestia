#!/bin/bash
# SLURM array job: one hestia fit per array task.
#
# Submit from the hestia repo root:
#   mkdir -p logs
#   N=$(Rscript data-raw/gen_swab_bias/run_task.R --n-tasks)
#   sbatch --array=1-${N}%50 data-raw/gen_swab_bias/submit_slurm.sh
#
# Then, once finished:
#   Rscript data-raw/gen_swab_bias/plot_results.R
#
# Adjust module loads / partition / time to your cluster. Each fit uses
# `chains` (default 4) cores; flexstanr sizes itself from --cpus-per-task.
# The hardest cells (2 d generation time, weekly swabs) may need most of the
# 12 h limit: submit tasks 1 and the last task first to calibrate.

#SBATCH --job-name=hestia-gsb
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out

# module load R   # <- edit for your cluster

cd "${SLURM_SUBMIT_DIR}"
Rscript data-raw/gen_swab_bias/run_task.R "${SLURM_ARRAY_TASK_ID}"
