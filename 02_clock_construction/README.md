# 02 - Clock construction

One clock for every combination of feature set, minimum read coverage, R-squared filter, penalty and age transformation, 3,750 in all.

## Fish split

`00_make_split.R` splits the 50 genetically inferred individuals into 35 training and 15 testing fish. An individual was sampled at one to four ages, so the split is the most balanced of 200 random choices: the one whose testing samples per age and recorded treatment are closest to 30% of each group. The training fish are given 10 random folds of 3 or 4 fish. All samples of an individual are in the same set and fold. The script also writes 100 repeats, each with a different random choice of training and testing fish made the same way. It is run once with a fixed seed.

## Feature matrices

`01_build_feature_matrices.R` builds one samples by features matrix per feature set and coverage setting, giving 75 matrices (25 feature sets, 3 coverage settings).

| Strategy | Settings |
|---|---|
| Single CpG | single CpGs |
| Tile | CpG-island tiles and RRBS-wide tiles (tiles across the 25 chromosomes), 7 widths (50 bp to 25 kb) |
| Cluster | DBSCAN clusters of CpG positions with minPts 5, at 10 values of eps, the maximum gap (50 bp to 22.5 kb). A cluster's value is the mean methylation of its CpGs. CpGs outside any cluster are left out |

## Fitting

`01b_write_task_list.R` lists 3,750 tasks, one per matrix, R-squared filter (none, 0.05, 0.1, 0.2, 0.3), penalty (lasso, elastic net with alpha 0.5) and age transformation (`none`, `log`, and `horvath_3`, `horvath_6` and `horvath_12`, the log-linear age of Horvath with adult age of 3, 6 or 12 months).

`02_fit_clock.R` fits one task with the functions in `fit_functions.R`.

1. Missing values are set to 0.
2. With an R-squared filter, features are kept when their squared Pearson correlation with (transformed) age on the training fish is above the threshold.
3. The penalty is chosen by 10-fold cross-validation on the training fish, at the lowest cross-validated mean squared error (lambda.min). The R-squared filter is redone on the training part of each fold.
4. The clock is the glmnet fit on all training fish at that penalty. It predicts the testing fish.
5. A configuration with fewer than 2 features in any fold or on all training fish has no clock.

With an age transformation the clock is fitted to the transformed age and predictions are converted back, so every error is in months. The training score is the median absolute error of the out-of-fold predictions on the training fish. Each fit file also holds the share of each sample's clock features that were missing and set to 0.

`bash run_clock_pipeline.sh construct` submits stages 01 to 03. The fitting array runs `WORKERS` tasks (default 200), each fitting a block of consecutive rows of the task list. Fits newer than their matrix and the split are skipped.

## `as_run/`

The scripts that produced `results_metrics.csv`, `results_predicted.csv` and `results_cpg.csv` in `data/clock_outputs/`. See `as_run/README.md`.
