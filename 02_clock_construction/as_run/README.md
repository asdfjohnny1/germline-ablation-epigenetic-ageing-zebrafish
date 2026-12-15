# Clock construction scripts behind data/clock_outputs

## Steps 1-5: candidate clocks (`step1-5_build_candidate_clocks/`)

| Script | CpG aggregation | Output scaffolds |
|---|---|---|
| `point_clock.R` | single CpGs | `results/point_clock/step4/*_clock_setup.rds` |
| `tile_clock.R` | CpG-island and whole-genome tiles | `results/tile_clock/step4/*_clock_setup.rds` |
| `cluster_dbscan_regions.R` | DBSCAN clusters of CpG positions (10 eps values) | clustered matrices read by `cluster_clock.R` |
| `cluster_clock.R` | mean methylation per cluster | `results/cluster_clock/step3.2/*_step_3_3.rds` |

Each script reshapes the matrices, computes per-feature R-squared with age and
mean methylation, applies the R-squared thresholds (none, 0.05, 0.1, 0.2, 0.3)
and writes one modelling scaffold per matrix and threshold.
`cluster_dbscan_regions.R` must finish before `cluster_clock.R`.

## Step 6: model fitting (`step6_final_model_fitting/`)

One script per aggregation strategy and regression family (`*_lasso.R`,
alpha = 1; `*_elastic_net.R`, alpha = 0.5). Each processes one scaffold:

1. Outer loop: fish are split 80/20 into a clock-building set and a held-out
   validation set, stratified by treatment and age.
2. Inner loop: a random number of candidate features is drawn, the
   clock-building set is split 75/25 by fish, and a penalised regression is
   fitted with 10-fold cross-validated lambda.
3. The selected features are refitted on the whole clock-building set and the
   refitted clock predicts the validation fish.
4. Validation metrics are recorded for the outer iteration with the highest
   validation R-squared.

Outer x inner iterations: 100 x 100, except Cluster elastic net (50 x 100).

`submit_step6_arrays.sh` lists the scaffolds for each strategy and submits the
six array jobs (`hpc_array_jobs/`), then the collation job in stage 03.

## Known issues

- Per-feature R-squared with age is computed on all samples before the
  train/validation split, so validation samples inform feature filtering.
- In `cluster_dbscan_regions.R`, the R-squared filter compares a number with a
  character threshold, so CpGs with R-squared below 1e-4 pass every threshold.
- `best_score` is never updated in step 6, so each outer iteration keeps its
  last inner fit rather than the best one.
- Splits use recorded fish IDs, which do not identify individuals, and
  cross-validation folds within glmnet are assigned per sample.
- Reported validation metrics are the maximum over outer iterations.

`01_build_feature_matrices.R` and `02_fit_clock.R` in the parent folder fit the
clocks without these issues.
