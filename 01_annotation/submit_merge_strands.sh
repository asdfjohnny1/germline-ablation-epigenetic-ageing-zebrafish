#!/bin/bash
# Merges the two strands of each CpG in the coverage files of SAMPLE_COV_DIR into MERGED_COV_DIR/Longitudinal_fin.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=merge_strands
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8
#SBATCH --time=1-00:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh
[[ -f "$GENOME_FASTA" && -s "$GENOME_FASTA" ]] || { echo "Missing genome FASTA '${GENOME_FASTA}' (set GENOME_FASTA in hpc_config.sh)" >&2; exit 1; }
module purge
module load gcc/11.1.0
module load R/4.5.1
Rscript environment/check_r_packages.R clock
Rscript 01_annotation/01_merge_strands.R "$SAMPLE_COV_DIR" "${MERGED_COV_DIR}/Longitudinal_fin"
