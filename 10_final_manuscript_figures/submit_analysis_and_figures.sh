#!/bin/bash
# Runs the analysis notebooks of stages 05 to 09 and draws the figures (run_all.R).
# Submit from the repository root after stage 05 and the region methylation.

#SBATCH --job-name=analysis_and_figures
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=64G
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
export LC_ALL=en_US.UTF-8
Rscript environment/check_r_packages.R
Rscript run_all.R
