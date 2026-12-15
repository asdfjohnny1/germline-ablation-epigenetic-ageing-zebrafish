# 08 - Functional context

`01_functional_context.Rmd` annotates the robust regions from stage 07.

- Genes overlapping or nearest to each robust region are tested for Gene
  Ontology enrichment (clusterProfiler) and GO/KEGG enrichment (g:Profiler),
  both against a background of genes near any CpG available for clock
  training.
- Polycomb group target (PCGT) enrichment: human PCGT genes (Bracken et al.
  2006) mapped to zebrafish orthologues with g:Profiler, tested with Fisher's
  exact test at gene level. The orthologue list is cached as
  `data/annotation/pcgt_zebrafish_orthologues.csv`.
- Genomic context: fractions of robust regions overlapping promoters (-2 kb to
  +500 bp of a TSS) and gene bodies, compared with 1,000 sets of
  width-matched random windows centred on candidate CpGs.

Inputs: `results/tables/robust_regions.csv` (stage 07),
`data/annotation/candidate_cpg_universe.csv.gz`,
`data/annotation/Bracken2006_PCGT_human.csv`.
Outputs: `results/tables/robust_region_genes.csv`, `go_enrichment_*.csv`,
`pcgt_enrichment.csv`, `genomic_context_permutation.csv`; panels
`panel_go_enrichment`, `panel_genomic_context`.
