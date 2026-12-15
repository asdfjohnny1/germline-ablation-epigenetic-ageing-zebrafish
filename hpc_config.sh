# Paths used by every HPC job in this repository. Edit here, then check them
# with: bash hpc_check_paths.sh

# Chapter 5 inputs (coverage files, BAMs, SNPs, genome)
export INPUT_ROOT=/gpfs/afm/IMMLER_S_School_Bio_sciences/JCDC/Chapter_5_Longitudinal_clock
# Outputs of the clock pipeline (merged coverage files, annotation matrices, clock fits)
export DATA_ROOT=${INPUT_ROOT}/literature_design_run
# Result tables, relative to the repository root
export RESULTS_DIR=results
# Bismark coverage files (*.cov.gz) of the longitudinal samples
export COV_DIR=${PWD}/data/cov_files
# Links to the coverage files of the samples with an inferred individual, made by run_clock_pipeline.sh
export SAMPLE_COV_DIR=${DATA_ROOT}/sample_cov
# Coverage files with both strands of each CpG merged, written by 01_annotation/01_merge_strands.R
export MERGED_COV_DIR=${DATA_ROOT}/merged_cov
# Bismark alignments (*.sam or *.bam) of the longitudinal samples
export ALIGN_DIR=${INPUT_ROOT}/Methylation_profiling/data/Bismark_sam_files/longitudinal
# GRCz11 primary assembly FASTA used for Bismark alignment (indexed with samtools faidx); also gives the CpG positions
# used to merge the two strands of each CpG
export GENOME_FA=${INPUT_ROOT}/pre_processing/genome/Danio_rerio.GRCz11.dna.primary_assembly.fa
export GENOME_FASTA=${GENOME_FA}
# danRer11 CpG islands (BED)
export CPG_ISLAND_BED=${INPUT_ROOT}/making_annotation_file/data/danRer11_CpGislands.bed
# Annotation matrices written by 01_annotation/making_annotation.R
export ANNOT_DIR=${DATA_ROOT}/annotation
# Sample sheet, inferred individuals and training and testing fish, read from this repository
export METADATA_FILE=${PWD}/data/metadata/final_metadata_uniqueID_new.xlsx
export GENETIC_ID_FILE=${PWD}/data/qc/genetic_identity_groups.csv
export SPLIT_FILE=${PWD}/data/fish_split.csv

# Slurm log folder of this run (log/slurm/<LOG_RUN>/<job name>/)
export LOG_RUN=${LOG_RUN:-main}

export TMPDIR=${DATA_ROOT}/tmp
mkdir -p "$TMPDIR" log 2>/dev/null || true
