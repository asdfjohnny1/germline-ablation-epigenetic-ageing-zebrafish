#!/bin/bash
# Collates the refits of the selected clock in the repeats (05_summarise_resplits.R). Run after
# submit_resplits.sh. Submit from the repository root.

#SBATCH --job-name=resplit_summary
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 05_clock_performance/05_summarise_resplits.R
