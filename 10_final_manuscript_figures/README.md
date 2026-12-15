# 10 - Final manuscript figures

`01_assemble_figures.R` combines the panel objects saved by stages 06-09
(`results/panel_*.rds`) into the manuscript figures in `figures/`.
Each figure is a PDF, with a PNG beside it where R can draw PNGs.

| Figure | Panels | Source |
|---|---|---|
| Figure 1 | A fin clips profiled per age and treatment; B predicted against chronological age | 06 `01_age_acceleration.Rmd` |
| Figure 2 | A Δ-Age by age and treatment; B rate of epigenetic ageing | 06 `01_age_acceleration.Rmd` |
| Figure 3 | A robust-region methylation by age; B between-fish dispersion; C GLF - GLC difference of every region by age; D regions that differ at 22 months | 07 |
| Figure 4 | Locomotor metrics at 24 months | 09 |
| Supplementary Figure 1 | SNP identity by state within and between inferred individuals, by the recorded labels of the two samples | 06 `02_sensitivity_analyses.Rmd` |
| Supplementary Figure 2 | A DNA concentration by group; B GLF - GLC Δ-Age at 22 months under each sensitivity analysis | 06 `02_sensitivity_analyses.Rmd` |
| Supplementary Figure 3 | Δ-Age against chronological age | 06 `01_age_acceleration.Rmd` |
| Supplementary Figure 4 | A PC1 of robust-region methylation; B drift direction; C heatmap of region methylation | 07 |
| Supplementary Figure 5 | A Gene Ontology enrichment (only when a term is significant); B genomic context against random windows | 08 |

`submit_analysis_and_figures.sh` runs every analysis notebook and then this
script on the cluster (`bash run_clock_pipeline.sh figures`).

Clock construction and performance figures (stage 05) belong to the
multi-tissue clock manuscript and are not assembled here.

```bash
Rscript 10_final_manuscript_figures/01_assemble_figures.R
```
