#!/bin/bash
# Builds the Point and Tile methylation matrices.
# Submit from the repository root (run_clock_pipeline.sh does this).

#SBATCH --job-name=making_annotation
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

cd "$SLURM_SUBMIT_DIR"
source hpc_config.sh

Rscript 01_annotation/making_annotation.R
