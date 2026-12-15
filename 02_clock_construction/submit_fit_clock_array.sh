#!/bin/bash
# Array job. Task i fits rows i * BLOCK to (i + 1) * BLOCK - 1 of task_list.csv (matrix x R-squared filter x
# penalty x age transform) in one R session with 02_fit_clock.R. Rows of one matrix are consecutive in the task list,
# so each task reads one or two matrices. Without BLOCK a task fits only row i.
# Submit from the repository root (submit_fit_arrays.sh does this).

#SBATCH --job-name=fit_clock
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH --time=7-00:00:00
#SBATCH -o log/%x-%A-%a.out
#SBATCH -e log/%x-%A-%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1

TASKS="${DATA_ROOT}/clock_fitting/feature_matrices/task_list.csv"
[[ -f "$TASKS" && -s "$TASKS" ]] || { echo "Missing $TASKS (written by 01b_write_task_list.R)" >&2; exit 1; }
BLOCK=${BLOCK:-1}
first=$(( SLURM_ARRAY_TASK_ID * BLOCK ))
Rscript 02_clock_construction/02_fit_clock.R "$TASKS" "$first" "$(( first + BLOCK - 1 ))"
