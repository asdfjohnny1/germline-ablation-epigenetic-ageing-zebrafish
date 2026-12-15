# Data

| Path | Contents |
|---|---|
| `metadata/final_metadata_uniqueID_new.xlsx` | Sample sheet: sequencing IDs, treatment, age, sex, fish ID |
| `fish_split.csv` | Training and testing fish and the 10 folds of the training fish |
| `fish_resplits.csv` | The same for 100 repeats with different training and testing fish |
| `clock_outputs/clock_predictions.csv.gz` | Predicted age of every sample by every clock (training out-of-fold, testing) |
| `clock_outputs/clock_coefficients.csv.gz` | Intercept and selected features with coefficients of every clock |
| `clock_outputs/results_metrics.csv` | Train and validation R² and MAE for every retained clock |
| `clock_outputs/results_predicted.csv` | Predicted age of every sample in every clock (train and validation rows) |
| `clock_outputs/results_cpg.csv` | Selected features of every clock |
| `methylation/region_methylation.csv.gz` | Read-weighted methylation of every clock-selected region per sample (strand-merged CpGs with at least 5 reads) |
| `annotation/candidate_cpg_universe.csv.gz` | Coordinates of CpGs covered by RRBS in caudal fin, used as enrichment background |
| `annotation/Bracken2006_PCGT_human.csv` | Human Polycomb group target genes (Bracken et al. 2006, Genes Dev 20:1123) |
| `annotation/pcgt_zebrafish_orthologues.csv` | Zebrafish orthologues of the PCGT genes (Entrez IDs), written by stage 08 |
| `behaviour/tracking/*.csv` | idtracker.ai x-y trajectories, one file per fish, named `<line>_<line fish number>_<fish ID>` (GA = GLF, WT = GLC) |
| `qc/sample_coverage_qc.csv` | Per-sample CpGs covered, depth and global CpG methylation from Bismark coverage files |
| `qc/genetic_identity_pairs.csv` | Pairwise genotype concordance between samples |
| `qc/genetic_identity_groups.csv` | Samples grouped into inferred individuals |
| `qc/dnd1_reads/` | Reads and per-base depth across dnd1 for each sample |
| `qc/dnd1_genotypes.csv` | dnd1 exon depth, fragment depth and fragment call per sample |
| `qc/snp_identity_pairs.csv` | Pairwise SNP identity by state between samples |
| `qc/dnd1_linked_snps.csv` | Individual genotypes at SNPs within 1 Mb of dnd1 by fragment call |
| `qc/dnd1_status.csv` | dnd1 status (GLF = dnd1 -/-, GLC) and recorded treatment per sample |
| `snps/chr*.vcf.gz` | Transversion SNP calls per chromosome (bcftools, all samples) |
| `behaviour/recording_log.csv` | Treatment, video folder, recording day and time, and inclusion flag for each recording |
| `behaviour/tracking_parameters.csv` | Frame rate, frame count, body length, video folder and untracked fraction per recording, from `09_behaviour/00_idtracker_parameters.py` |

Treatment codes in the raw files: `DND_1`/`GA` = germline-free (GLF), `WT` =
germline-carrying (GLC).

Raw RRBS reads: ENA accession PRJEB102813. Bismark coverage files and the
full per-CpG methylation matrices are produced by the companion pipeline
repository and are not included here.
