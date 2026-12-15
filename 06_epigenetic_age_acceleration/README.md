# 06 - Epigenetic age acceleration

`01_age_acceleration.Rmd` estimates epigenetic ageing per sample and compares
GLC and GLF fish.

- Predicted age: the selected clock is refitted in 100 repeats, and a sample's
  predicted age is the median over the repeats in which its fish was a testing
  fish.
- Δ-Age: predicted minus chronological age, tested with
  `delta_age ~ Treatment * Age + (1 | fish)`, with Age as a factor, and GLF - GLC
  contrasts at each age. The Δ-Age of the testing fish of the main split is
  also summarised by age and treatment.
- Prediction bias: Δ-Age against chronological age, showing the
  regression-to-the-mean slope common to penalised-regression clocks.
- Rate of epigenetic ageing: `predicted_age ~ Age * Treatment + (1 | fish)`.
  The Age slope per treatment is the change in predicted age per month.

Inputs: `results/clock_benchmarking/resplit_sample_ages.csv`,
`selected_clock_predictions.csv`, `data/metadata/final_metadata_uniqueID_new.xlsx`.
Outputs: `results/tables/predicted_ages.csv`, `age_acceleration_*.csv`,
`ageing_rate_*.csv`; panels `panel_predicted_vs_chronological`,
`panel_age_acceleration_by_age`, `panel_ageing_rate`, `panel_delta_age_bias`.

`02_sensitivity_analyses.Rmd` refits the age-acceleration and robust-region
methylation models with extracted DNA concentration, and the age-acceleration
model also with coverage, as covariates, and repeats the age-acceleration
analysis without samples lacking data at more than 10% of clock features, under
every clock of the main split, leaving out one fish at a time, testing for differences
between fish that did and did not reach 22 months, and comparing within-fish
change from 16 to 22 months. It needs `results/robust_region_methylation.rds`
from stage 07 and `data/qc/sample_coverage_qc.csv`.
Outputs: `results/tables/technical_covariates_by_group.csv`,
`age_acceleration_adjusted.csv`, `age_acceleration_without_filled_samples.csv`,
`age_acceleration_all_clocks.csv`, `age_acceleration_label_sensitivity.csv`.
