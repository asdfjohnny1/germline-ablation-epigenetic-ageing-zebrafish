# 07 - Robust region methylation

`01_robust_region_methylation.Rmd` defines robust clock regions and follows
their methylation over age.

- Robust regions: selected features from all clocks are merged into
  non-overlapping genomic regions; a region is robust when features from at
  least 10% of distinct models fall within it.
- Methylation: `methylation ~ Treatment * Age + (1 | fish) + (1 | region)`,
  with Age as a factor, and GLF - GLC contrasts at each age; a continuous-age
  model with region-specific slopes tests for different rates of change.
- Individual regions: GLC and GLF compared at each age with a Wilcoxon rank-sum
  test, Benjamini-Hochberg corrected across regions.
- Multivariate structure: principal components of region methylation, each
  tested with a fish random intercept.
- Epigenetic drift: (i) direction, the age slope per region signed towards 50%
  methylation; (ii) dispersion, the between-fish standard deviation per region,
  treatment and age.

Inputs: `data/clock_outputs/clock_coefficients.csv.gz`,
`results/clock_benchmarking/benchmark_table.csv`,
`data/methylation/region_methylation.csv.gz`, sample metadata.
Outputs: `results/tables/robust_regions.csv`, `region_methylation_*.csv`,
`region_pca_tests.csv`, `drift_*.csv`; panels `panel_region_methylation_by_age`,
`panel_region_pc1_by_age`, `panel_drift_direction`, `panel_drift_dispersion`,
`panel_region_differences`, `panel_region_trajectories`, `panel_region_heatmap`.
