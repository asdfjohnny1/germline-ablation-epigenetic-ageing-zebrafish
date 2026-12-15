# Germline ablation and somatic epigenetic ageing in zebrafish

Code accompanying a longitudinal study of DNA-methylation ageing in the caudal
fin of germline-carrying (GLC) and germline-free (GLF, *dnd1* mutant) male
zebrafish (*Danio rerio*). Fish were fin-clipped at 4, 10, 16 and 22 months
and profiled by reduced representation bisulfite sequencing (RRBS). Epigenetic
age was estimated with caudal-fin clocks built with the design of the companion
multi-tissue clock study: single CpGs, tiles and clusters of CpGs, three
minimum read coverages, R-squared filters, two penalties (lasso, elastic net)
and five age transformations, or 3,750 configurations. Locomotor behaviour was
recorded at 24 months.

The 50 genetically inferred individuals are split once into 35 training and 15
testing fish, balanced by age and recorded treatment. The clock with the lowest
median absolute error on the training fish, from 10-fold cross-validation
grouped by fish, is selected. It is refitted in 100 repeats with different
training and testing fish, and GLF and GLC fish are compared with the median
prediction of each sample over the repeats in which its fish was a testing
fish.

## Pipeline

| Stage | Folder | What it does |
|---|---|---|
| 0 | [`00_setup/`](00_setup/) | Shared paths, palette, figure theme, data loaders and plotting helpers for the analysis notebooks |
| 1 | [`01_annotation/`](01_annotation/) | Strand merging and methylation matrices from the Bismark coverage files |
| 2 | [`02_clock_construction/`](02_clock_construction/) | The fish split, feature matrices and the fit of every clock configuration |
| 3 | [`03_combine_results/`](03_combine_results/) | Collation of the fits |
| 4 | [`04_sample_qc/`](04_sample_qc/) | Per-sample coverage summaries, genetic identity of samples, methylation of the clock regions |
| 5 | [`05_clock_performance/`](05_clock_performance/) | Accuracy by design option, the selected clock and its refits in 100 repeats |
| 6 | [`06_epigenetic_age_acceleration/`](06_epigenetic_age_acceleration/) | Predicted minus chronological age in GLF and GLC fish, ageing rate and sensitivity analyses |
| 7 | [`07_robust_region_methylation/`](07_robust_region_methylation/) | Regions repeatedly selected by clocks: methylation trajectories and drift |
| 8 | [`08_functional_context/`](08_functional_context/) | Gene Ontology, Polycomb target and promoter/gene-body context of robust regions |
| 9 | [`09_behaviour/`](09_behaviour/) | Locomotor metrics from idtracker.ai trajectories |
| 10 | [`10_final_manuscript_figures/`](10_final_manuscript_figures/) | Assembles main and supplementary figures |

Each stage folder has its own README.

## Running

The pipeline runs on a SLURM cluster. Set the paths in `hpc_config.sh` and
check them with `bash hpc_check_paths.sh`, which also lists any R package that
is missing. Run the whole pipeline with `all`, or one step at a time, from the
repository root.

| Command | Does | Writes to |
|---|---|---|
| `bash run_clock_pipeline.sh all` | Every step below as one chain of jobs | `$DATA_ROOT`, `data/` and `results/` |
| `bash run_clock_pipeline.sh construct` | Stages 01 to 03 | `$DATA_ROOT` |
| `bash run_clock_pipeline.sh benchmark` | Stage 05 scripts 01 to 03 | `results/clock_benchmarking/`, `data/clock_outputs/` |
| `bash run_clock_pipeline.sh resplits` | Stage 05 refits in 100 repeats | `results/clock_benchmarking/` |
| `bash run_clock_pipeline.sh regions` | Methylation of the clock regions (stage 04) | `data/methylation/` |
| `bash run_clock_pipeline.sh figures` | Analysis notebooks of stages 05 to 09 and the figures | `results/`, `10_final_manuscript_figures/figures/` |
| `bash run_clock_pipeline.sh analyse` | The four steps above, chained | as above |
| `bash run_clock_pipeline.sh status` | Lists missing files of `expected_outputs.txt` | |

`all` moves an earlier `results/` to `results_previous/` before it starts. Job
logs are written to `log/slurm/<run>/<job name>/`, with `<run>` set by
`LOG_RUN` (default `main`).

Genotyping (`bash 04_sample_qc/submit_genotyping.sh`) and the genetic identity
of the samples (`04_sample_qc/02_genetic_identity_from_coverage.R`) are run
once beforehand; their outputs are in `data/qc/`.

With the output tables in place, the notebooks and figures can also be run on
any computer with `Rscript run_all.R`. Stage 08 queries g:Profiler when there
is internet access.

## Fish split

`data/fish_split.csv` holds the training and testing fish and the 10 folds of
the training fish, and `data/fish_resplits.csv` holds the 100 repeats. Both are
written by `Rscript 02_clock_construction/00_make_split.R` with a fixed seed,
so every run uses the same fish.

## Data

Inputs needed to reproduce stages 05-10 are in [`data/`](data/README.md). Raw
RRBS reads are deposited at ENA under accession PRJEB102813.

## Environment

R 4.5 with the CRAN and Bioconductor packages listed in
[`environment/R_dependencies.txt`](environment/R_dependencies.txt), installed
with `Rscript environment/R_dependencies.R`.

## Citation and licence

See [`CITATION.cff`](CITATION.cff). Code is released under the MIT licence
([`LICENSE`](LICENSE)).
