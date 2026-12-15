# 00 - Setup

`00_config.R` is sourced at the top of every analysis notebook. It defines:

- paths to every input in `data/` and to the `results/` output folder
- the colour palette (GLC `#0072B2`, GLF `#E69F00`; Cluster, Point and Tile
  aggregation colours) and the shared `plot_theme`
- `halfeye()`, the half-violin used for all distributions: density, 50% and
  95% intervals and a black point at the median
- `halfeye_by_age()`, the same layout split by chronological age with GLC and
  GLF side by side
- helpers that place significance brackets from model-based contrasts, drawn
  only when p < 0.05
- loaders for sample metadata, clock scores, predicted ages and selected features; fish identity
  is the genetically inferred individual from `04_sample_qc`; treatment is the
  label recorded at sampling (genotyped at 4 months, tank of origin afterwards)

