# 03 - Combine results

`01_collate_cv_fits.R` reads every fit of stage 02 and writes, under `$DATA_ROOT/clock_fitting/collated/`:

| File | Contents |
|---|---|
| `clock_summary.csv` | one row per configuration, with "clock" or "no clock" and the training and testing scores |
| `clock_predictions.csv.gz` | predicted age of every sample by every clock (training out-of-fold, testing) |
| `clock_coefficients.csv.gz` | intercept and selected features with coefficients of every clock |
| `clock_folds.csv.gz` | fish, samples and filtered features in each fold |
| `unreadable_fits.csv` | fits that could not be read, if any |

The fitting launcher of stage 02 submits `submit_collate_cv_fits.sh` once every fit has succeeded.

`as_run/collate_model_metrics.R` collated the outputs of `02_clock_construction/as_run/` into the `results_*.csv` tables in `data/clock_outputs/`.
