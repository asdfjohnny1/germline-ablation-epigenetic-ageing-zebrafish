# Assembles the main and supplementary manuscript figures from the panel
# objects saved by stages 06-09 (results/panel_*.rds) and writes them to
# 10_final_manuscript_figures/figures/.

source(here::here("00_setup", "00_config.R"))

panel <- function(name) {
  path <- file.path(dir_results, paste0(name, ".rds"))
  stop_if_missing(path)
  readRDS(path)
}

write_figure <- function(plot, name, width, height) {
  write_plot(plot, file.path(dir_figs, name), width, height)
  message("Saved ", name)
}

tag <- function(p, collect = FALSE) {
  if (collect) p <- p + plot_layout(guides = "collect")
  p + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 20, face = "bold"),
          legend.position = "bottom")
}

# ---- Main figures ------------------------------------------------------------
fig1 <- (panel("panel_samples_by_age") | panel("panel_predicted_vs_chronological")) +
  plot_layout(widths = c(1, 1))
fig1 <- tag(fig1)
write_figure(fig1, "Figure_1_design_and_epigenetic_age", 13, 6.5)

fig2 <- (panel("panel_age_acceleration_by_age") / panel("panel_ageing_rate")) +
  plot_layout(heights = c(1.6, 0.8))
fig2 <- tag(fig2)
write_figure(fig2, "Figure_2_epigenetic_age_acceleration", 9, 10)

fig3 <- (panel("panel_region_methylation_by_age") | panel("panel_drift_dispersion")) /
  panel("panel_region_differences") / panel("panel_region_trajectories")
fig3 <- tag(fig3 + plot_layout(heights = c(1, 0.9, 0.9)))
write_figure(fig3, "Figure_3_robust_region_methylation", 16, 17)

fig4 <- panel("panel_behaviour")
write_figure(fig4, "Figure_4_behaviour", 13, 11)

# ---- Supplementary figures ---------------------------------------------------
supp1 <- panel("panel_genetic_identity")
write_figure(supp1, "Supplementary_Figure_1_genetic_identity", 8, 6.5)

supp2 <- free(panel("panel_dna_concentration")) / panel("panel_sensitivity_22_months")
supp2 <- tag(supp2)
write_figure(supp2, "Supplementary_Figure_2_technical_confounding_and_sensitivity", 10, 12)

supp3 <- panel("panel_delta_age_bias")
write_figure(supp3, "Supplementary_Figure_3_delta_age_bias", 6.5, 6.5)

supp4 <- ((panel("panel_region_pc1_by_age") / panel("panel_drift_direction")) |
            panel("panel_region_heatmap")) +
  plot_layout(widths = c(1, 0.9))
supp4 <- tag(supp4)
write_figure(supp4, "Supplementary_Figure_4_region_structure_and_drift", 16, 11)

# The Gene Ontology panel exists only when a term is significant
has_go <- file.exists(file.path(dir_results, "panel_go_enrichment.rds"))
supp5 <- if (has_go) {
  tag((panel("panel_go_enrichment") | panel("panel_genomic_context")) + plot_layout(widths = c(1.4, 1)))
} else {
  panel("panel_genomic_context")
}
write_figure(supp5, "Supplementary_Figure_5_functional_context", if (has_go) 17 else 7, 6.5)
