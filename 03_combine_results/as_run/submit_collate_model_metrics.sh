#!/bin/bash
# Collates all step-6 model objects into the results_*.csv tables.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=collate_models
#SBATCH --partition=compute
#SBATCH --mem=100G
#SBATCH --cpus-per-task=2
#SBATCH --time=7-00:00:00
#SBATCH -o log/%x-%j.out
#SBATCH -e log/%x-%j.err

module purge
module load gcc/11.1.0
module load R/4.5.1
module load OpenJDK/jdk-23.0.2

: "${EPICLOCK_ROOT:?Set EPICLOCK_ROOT to the HPC project directory}"
cd "$SLURM_SUBMIT_DIR"
export TMPDIR="${EPICLOCK_ROOT}/tmp"
mkdir -p "$TMPDIR"

Rscript 03_combine_results/as_run/collate_model_metrics.R
