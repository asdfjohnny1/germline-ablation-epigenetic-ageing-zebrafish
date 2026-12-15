# 01 - Annotation

`01_merge_strands.R` merges the two strands of each CpG in the Bismark coverage files. Reads on the C of the top strand (position p) and of the bottom strand (position p + 1) are added up and reported at p. CpG positions come from the GRCz11 FASTA (`$GENOME_FASTA`). The merged files go to `$MERGED_COV_DIR/Longitudinal_fin/`, and `merge_summary.csv` counts the positions merged per file.

`making_annotation.R` reads the merged files with methylKit and builds percent-methylation matrices for three coverage settings, `min5`, `min10` and `min20` (at least 5, 10 or 20 reads). There is no upper coverage cut. CpGs present in at least 90% of samples are kept, and the job stops if any CpG is below 90%.

Outputs under `$ANNOT_DIR`

- `point_clock/Longitudinal_fin/` has one single-CpG matrix per setting
- `tile_clock/cpg_island_tile_clock/Longitudinal_fin/` and `tile_clock/whole_genome_tile_clock/Longitudinal_fin/` (the RRBS-wide tiles) have tiles of 50, 100, 500, 1,000, 2,000, 5,000 and 25,000 bp, where a tile is the pooled read counts of its CpGs

Only samples with an inferred individual in `data/qc/genetic_identity_groups.csv` are used. `run_clock_pipeline.sh` links their coverage files from `$COV_DIR` into `$SAMPLE_COV_DIR` and lists any other file it leaves out.

Inputs are these coverage files, the genome FASTA and the danRer11 CpG-island BED file `$CPG_ISLAND_BED`. `bash run_clock_pipeline.sh construct` submits `submit_merge_strands.sh` and then `submit_making_annotation.sh`.
