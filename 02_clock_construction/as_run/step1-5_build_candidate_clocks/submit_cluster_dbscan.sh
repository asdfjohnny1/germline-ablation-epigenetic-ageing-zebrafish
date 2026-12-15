#!/bin/bash
# Steps 1-5 of clock construction: cluster_dbscan_regions.R.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=cluster_dbscan_steps1to5
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --mem=700G
#SBATCH --cpus-per-task=20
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

Rscript 02_clock_construction/as_run/step1-5_build_candidate_clocks/cluster_dbscan_regions.R
