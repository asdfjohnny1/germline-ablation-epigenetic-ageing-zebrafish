#!/bin/bash
# Collates all cross-validated clock fits.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=collate_cv_fits
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=128G
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 03_combine_results/01_collate_cv_fits.R
