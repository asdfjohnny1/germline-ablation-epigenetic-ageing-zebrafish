#!/bin/bash
# Array job. Task i refits the selected clock in one of 100 repeats (04_resplit_selected_clocks.R). Run after submit_benchmarking.sh. Submit from the repository root.

#SBATCH --job-name=resplit_clocks
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=64G
#SBATCH --cpus-per-task=2
#SBATCH --time=1-00:00:00
#SBATCH --array=0-99
#SBATCH -o log/%x-%A-%a.out
#SBATCH -e log/%x-%A-%a.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 05_clock_performance/04_resplit_selected_clocks.R "$SLURM_ARRAY_TASK_ID"
