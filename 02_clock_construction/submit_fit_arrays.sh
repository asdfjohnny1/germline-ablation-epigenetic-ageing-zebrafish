#!/bin/bash
# Writes task_list.csv and submits one fitting array of WORKERS tasks (default 200), then the collation job once all
# tasks succeed. Each task fits a block of consecutive rows of the task list, so the queue holds WORKERS jobs however
# many fits there are. Fits newer than their matrix and the split are skipped.
# FIT_MEM and FIT_CPUS set the memory and CPUs of each task (default 64G and 2).
# THEN_ANALYSE=1 also submits the analyses of stages 04 to 10 to run after the collation.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=submit_fits
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
[[ -f hpc_config.sh ]] || { echo "Run from the repository root" >&2; exit 1; }
source hpc_config.sh
source slurm_log.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 02_clock_construction/01b_write_task_list.R
TASKS="${DATA_ROOT}/clock_fitting/feature_matrices/task_list.csv"
[[ -f "$TASKS" && -s "$TASKS" ]] || { echo "Missing $TASKS" >&2; exit 1; }
N=$(( $(wc -l < "$TASKS") - 1 ))
MAX=$(scontrol show config | awk '/^MaxArraySize/ {print $3}')
[[ "$MAX" =~ ^[0-9]+$ && "$MAX" -gt 0 ]] || { echo "Could not read MaxArraySize from scontrol" >&2; exit 1; }
WORKERS=${WORKERS:-200}
(( WORKERS <= MAX )) || WORKERS=$MAX
(( WORKERS <= N )) || WORKERS=$N

BLOCK=$(( (N + WORKERS - 1) / WORKERS ))
WORKERS=$(( (N + BLOCK - 1) / BLOCK ))
fits=$(slurm_submit --export=ALL,BLOCK=${BLOCK} --mem=${FIT_MEM:-64G} --cpus-per-task=${FIT_CPUS:-2} --array=0-$((WORKERS - 1)) 02_clock_construction/submit_fit_clock_array.sh)
collate=$(slurm_submit --dependency=afterok:${fits} 03_combine_results/submit_collate_cv_fits.sh)
echo "Submitted ${N} fits as ${WORKERS} tasks of ${BLOCK} rows (${fits}) and the collation ${collate}"
if [[ "${THEN_ANALYSE:-0}" == "1" ]]; then AFTER=${collate} bash run_clock_pipeline.sh analyse; fi
