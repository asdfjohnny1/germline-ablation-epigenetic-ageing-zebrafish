# 05 - Clock performance

Selects the clock from the collated tables of stage 03, refits it in 100 repeats and describes the accuracy of every clock by design option.

| Term | Meaning |
|---|---|
| Training score | Median absolute error, in months, of the out-of-fold predictions on the training fish. Clocks are ranked by it. Ties go to the higher training Pearson r, then to the option listed first for each design choice in `00_helpers.R` |
| Testing values | Median absolute error and Pearson r of the predictions on the testing fish, which play no part in fitting or ranking |
| No clock | A configuration with fewer than 2 features in a fold or on all training fish |

| Script | Does | Writes |
|---|---|---|
| `01_prepare_benchmark_table.R` | Adds the design factors to every configuration | `benchmark_table.csv`, `no_clock_counts.csv` |
| `02_select_clocks.R` | The selected clock (best training score) and the best clock for each option of each design choice | `selected_clocks.csv`, `option_clocks.csv` |
| `03_predict_selected_clocks.R` | Predicted age of every sample by the selected clock and its scores by set and treatment | `selected_clock_predictions.csv`, `selected_clock_summary.csv` |
| `04_resplit_selected_clocks.R` | Refits the selected clock in one of the 100 repeats, one array task per repeat | `$DATA_ROOT/clock_fitting/resplits/` |
| `05_summarise_resplits.R` | Testing scores over the repeats, and the predicted age of every sample as its median over the repeats in which its fish was a testing fish | `resplit_scores.csv`, `resplit_summary.csv`, `resplit_predictions.csv`, `resplit_sample_ages.csv` |
| `06_clock_performance.Rmd` | Accuracy of all clocks by design option, described without statistical tests because the clocks share samples | `results/tables/model_counts.csv`, `performance_by_option.csv` |

Tables of scripts 01 to 05 go to `results/clock_benchmarking/`. Scripts 01 to 03 run with `bash run_clock_pipeline.sh benchmark`, scripts 04 and 05 with `resplits`, and the notebook with `figures`.
