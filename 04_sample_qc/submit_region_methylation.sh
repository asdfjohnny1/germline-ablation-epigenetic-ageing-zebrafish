#!/bin/bash
# Region methylation of every clock-selected region from the merged coverage files
# (08_region_methylation_from_coverage.R). Submit from the repository root after stage 05.

#SBATCH --job-name=region_methylation
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript 04_sample_qc/08_region_methylation_from_coverage.R "${MERGED_COV_DIR}/Longitudinal_fin"
