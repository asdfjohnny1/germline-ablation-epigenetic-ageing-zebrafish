# 04 - Sample QC

| Script | Input | Output |
|---|---|---|
| `01_sample_qc_from_coverage.R` | Bismark coverage files | `data/qc/sample_coverage_qc.csv`: CpGs covered, CpGs at 5x or more, depth and global CpG methylation per sample |
| `02_genetic_identity_from_coverage.R` | Bismark coverage files | `data/qc/genetic_identity_pairs.csv` and `genetic_identity_groups.csv`: pairwise genotype concordance and inferred individuals |
| `03_check_validation_split.R` | step-6 model objects | per-model check of whether validation fish contributed to the training data of the reported clock |

`02_genetic_identity_from_coverage.R` calls genotype-like states at CpGs that
are fully methylated in most samples but read close to 50% or 0% in others,
the signature of a SNP that destroys the CpG. Samples from the same fish agree
at these sites; different fish, all full siblings, agree at about a quarter of
them. Pairs with concordance of 0.9 or more are joined into inferred
individuals.

```bash
Rscript 04_sample_qc/01_sample_qc_from_coverage.R /path/to/cov_files
Rscript 04_sample_qc/02_genetic_identity_from_coverage.R /path/to/cov_files
Rscript 04_sample_qc/03_check_validation_split.R /path/to/step6/outputs validation_split_check.csv
```

## Genotyping from the alignments (HPC)

| Script | Input | Output |
|---|---|---|
| `04_sort_alignments.sh` | Bismark SAM or BAM files | sorted, indexed `<sample>.bam` in `$INPUT_ROOT/sorted_bams/` |
| `05_dnd1_reads.sh` | sorted BAMs | `data/qc/dnd1_reads/`: reads and per-base depth across dnd1 for each sample |
| `07_call_snps.sh` | sorted BAMs, GRCz11 FASTA | `$INPUT_ROOT/snps/chr<N>.vcf.gz`: biallelic transversion SNPs with QUAL of 30 or more, one file per chromosome |

`submit_genotyping.sh` submits all three with SLURM dependencies:

```bash
bash 04_sample_qc/submit_genotyping.sh
```

Paths (`ALIGN_DIR`, `GENOME_FA`, `INPUT_ROOT`) are set in `hpc_config.sh`.

Transitions (C/T and G/A) are excluded from SNP calls because bisulfite
conversion produces the same differences at unmethylated cytosines.

## dnd1 and region methylation

| Script | Input | Output |
|---|---|---|
| `06_dnd1_genotype.R` | `data/qc/dnd1_reads/` | `data/qc/dnd1_indel_events.csv`, `dnd1_genotypes.csv`: allele fraction of each recurrent indel and exon depth per sample, with treatment labels and inferred individuals |
| `09_snp_identity_and_dnd1_status.R` | `data/snps/`, inferred individuals, dnd1 fragment calls | `data/qc/snp_identity_pairs.csv` (SNP identity by state between samples), `data/qc/dnd1_linked_snps.csv` (genotypes of fragment-absent and fragment-present individuals at SNPs within 1 Mb of dnd1), `data/qc/dnd1_status.csv` (dnd1 status per sample) |
| `08_region_methylation_from_coverage.R` | strand-merged coverage files, features of every clock | `data/methylation/region_methylation.csv.gz`: read-weighted methylation of every clock-selected region (CpGs with at least 5 reads) |

The dnd1 line carries a 5-bp deletion inside the genotyping amplicon
chr14:7,402,216-7,402,426 (exon 3; primers GGGTCCTGCTCCTGGTTC and
CTGATGCAGCGTGGTGAC). RRBS reads cover only the MspI fragment
chr14:7,402,211-7,402,284 within the amplicon, so the deletion is detectable
directly only if it falls in that fragment. The fragment ends at the MspI site
chr14:7,402,282-7,402,285, inside the amplicon. Samples with no reads on the
fragment (`fragment_call` "absent") are homozygous for one chr14 haplotype at
every informative SNP within 1 Mb of dnd1, and no sample with reads is; these
samples are assigned dnd1 -/- (GLF).

```bash
Rscript 04_sample_qc/06_dnd1_genotype.R
Rscript 04_sample_qc/09_snp_identity_and_dnd1_status.R data/snps
bash run_clock_pipeline.sh regions
```
