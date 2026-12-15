#!/bin/bash
# Builds the Point, Tile and Cluster feature matrices.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=feature_matrices
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=300G
#SBATCH --cpus-per-task=4
#SBATCH --time=2-00:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 02_clock_construction/01_build_feature_matrices.R
