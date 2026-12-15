# Shared configuration sourced by every analysis notebook: paths, palette,
# figure theme, data loaders and plotting helpers.

suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(ggplot2)
  library(ggdist)
  library(ggpubr)
  library(patchwork)
})

# ---- Paths -------------------------------------------------------------------
dir_data    <- here("data")
dir_results <- here("results")
dir_figs    <- here("10_final_manuscript_figures", "figures")
dir.create(file.path(dir_results, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(dir_figs, showWarnings = FALSE, recursive = TRUE)

path_metadata    <- file.path(dir_data, "metadata", "final_metadata_uniqueID_new.xlsx")
dir_bench        <- file.path(dir_results, "clock_benchmarking")
path_clock_pred  <- file.path(dir_data, "clock_outputs", "clock_predictions.csv.gz")
path_clock_coef  <- file.path(dir_data, "clock_outputs", "clock_coefficients.csv.gz")
path_region_meth <- file.path(dir_data, "methylation", "region_methylation.csv.gz")
path_genetic_id  <- file.path(dir_data, "qc", "genetic_identity_groups.csv")
path_dnd1_status <- file.path(dir_data, "qc", "dnd1_status.csv")
path_universe    <- file.path(dir_data, "annotation", "candidate_cpg_universe.csv.gz")
path_pcgt        <- file.path(dir_data, "annotation", "Bracken2006_PCGT_human.csv")
path_tracking    <- file.path(dir_data, "behaviour", "tracking")
path_rec_log     <- file.path(dir_data, "behaviour", "recording_log.csv")
path_track_par   <- file.path(dir_data, "behaviour", "tracking_parameters.csv")

stop_if_missing <- function(...) {
  paths <- c(...)
  miss <- paths[!file.exists(paths)]
  if (length(miss)) stop("Missing required input(s):\n", paste(miss, collapse = "\n"))
}

# ---- Palette -----------------------------------------------------------------
master_pal <- c(
  GLF = "#E69F00", GLC = "#0072B2",
  Cluster = "#4A8D8A", Point = "#D79A4A", Tile = "#C46E7A",
  Elastic_net = "#E6AB02", Lasso = "#66A61E",
  Promoter = "#E6AB02", Gene_body = "#66A61E", TE = "#8C8C8C"
)
treatment_levels <- c("GLC", "GLF")

# ---- Theme -------------------------------------------------------------------
plot_theme <- theme_classic2(base_size = 16) +
  theme(
    axis.title   = element_text(size = 16, face = "bold"),
    axis.text    = element_text(size = 16, face = "bold"),
    strip.text   = element_text(size = 16, face = "bold"),
    legend.text  = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "gray95"),
    plot.title   = element_text(size = 16, face = "bold")
  )

# Half-violin with 50% and 95% intervals and a black point at the median.
halfeye <- function(...) {
  ggdist::stat_halfeye(
    adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
    justification = -0.15, point_colour = "black", alpha = 0.6, ...
  )
}

p_to_stars <- function(p) {
  dplyr::case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ NA_character_)
}

# Significance brackets for model-based contrasts. `contrasts` needs columns
# group1, group2, p (and optionally a facet column). Non-significant contrasts
# are dropped so no bracket is drawn for them.
bracket_df <- function(contrasts, y_values, step = 0.07, start = 0.10) {
  rng <- range(y_values, na.rm = TRUE)
  span <- diff(rng); if (!is.finite(span) || span == 0) span <- 1
  contrasts %>%
    mutate(label = p_to_stars(p)) %>%
    filter(!is.na(label)) %>%
    mutate(y.position = rng[2] + start * span + (row_number() - 1) * step * span)
}

add_brackets <- function(p, brackets, size = 5) {
  if (is.null(brackets) || nrow(brackets) == 0) return(p)
  p + ggpubr::stat_pvalue_manual(brackets, label = "label", tip.length = 0,
                                 size = size, inherit.aes = FALSE)
}

n_label_df <- function(df, x, y_values, by = NULL) {
  df %>%
    count(across(all_of(c(x, by))), name = "n") %>%
    mutate(label = paste0("n = ", n),
           y = max(y_values, na.rm = TRUE) + 0.04 * diff(range(y_values, na.rm = TRUE)))
}

# Half-violins of `y` per chronological age, GLC and GLF side by side, with a
# bracket over each age whose GLF - GLC contrast has p < 0.05. `contrasts`
# needs columns Age and p.value.
halfeye_by_age <- function(df, y, ylab, contrasts = NULL, hline = NULL, dodge = 0.8) {
  df <- df %>% mutate(Age_f = factor(Age, levels = c(4, 10, 16, 22)))
  yr <- range(df[[y]], na.rm = TRUE)
  nl <- df %>% count(Age_f, Treatment) %>%
    mutate(x = as.numeric(Age_f) + ifelse(Treatment == "GLC", -dodge / 4, dodge / 4),
           yy = yr[2] + 0.20 * diff(yr), label = paste0("n = ", n))
  p <- ggplot(df, aes(Age_f, .data[[y]], colour = Treatment, fill = Treatment))
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey50")
  p <- p +
    ggdist::stat_halfeye(adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
                         justification = -0.15, point_colour = "black", alpha = 0.6,
                         position = position_dodge(width = dodge)) +
    geom_text(data = nl, aes(x, yy, label = label, colour = Treatment), inherit.aes = FALSE,
              size = 3.2, fontface = "bold", show.legend = FALSE) +
    scale_colour_manual(values = master_pal) +
    scale_fill_manual(values = master_pal) +
    labs(x = "Chronological Age (months)", y = ylab, colour = "", fill = "") +
    plot_theme + theme(legend.position = "bottom")
  if (!is.null(contrasts)) {
    br <- contrasts %>%
      mutate(label = p_to_stars(p.value), Age_f = factor(Age, levels = c(4, 10, 16, 22))) %>%
      filter(!is.na(label)) %>%
      mutate(x = as.numeric(Age_f), yy = yr[2] + 0.08 * diff(yr))
    if (nrow(br) > 0) {
      p <- p +
        geom_segment(data = br, aes(x = x - dodge / 4, xend = x + dodge / 4, y = yy, yend = yy),
                     inherit.aes = FALSE) +
        geom_text(data = br, aes(x = x, y = yy + 0.025 * diff(yr), label = label),
                  inherit.aes = FALSE, size = 5)
    }
  }
  p
}

# Writes <path>.pdf, with Cairo when R has it, and <path>.png where R can draw one. The PNG is skipped with a message
# otherwise, and a PNG of an earlier run is removed so that it cannot be taken for the current figure.
write_plot <- function(plot, path, width, height, dpi = 400) {
  ggsave(paste0(path, ".pdf"), plot, width = width, height = height, bg = "white",
         device = if (capabilities("cairo")) cairo_pdf else grDevices::pdf)
  unlink(paste0(path, ".png"))
  tryCatch(suppressWarnings(ggsave(paste0(path, ".png"), plot, width = width, height = height, dpi = dpi, bg = "white")),
           error = function(e) message("No PNG for ", basename(path), ": ", conditionMessage(e)))
}

save_fig <- function(plot, name, width, height, dpi = 400) {
  write_plot(plot, file.path(dir_results, name), width, height, dpi)
  saveRDS(plot, file.path(dir_results, paste0(name, ".rds")))
  invisible(plot)
}

# ---- Data loaders ------------------------------------------------------------
recode_treatment <- function(x) {
  factor(dplyr::recode(x, DND_1 = "GLF", WT = "GLC"), levels = treatment_levels)
}

# Fish identity is the genetically inferred individual (genotype-like CpGs,
# 04_sample_qc/02_genetic_identity_from_coverage.R); recorded fish IDs do not
# identify individuals.
fish_lookup <- function() {
  stop_if_missing(path_genetic_id)
  g <- read_csv(path_genetic_id, show_col_types = FALSE)
  setNames(g$genetic_id, g$sample)
}
make_fish_id <- function(sample) {
  lk <- fish_lookup()
  ifelse(sample %in% names(lk), lk[sample], paste0("unassigned_", sample))
}

# Treatment is the label recorded at sampling (genotyped at 4 months, tank of
# origin afterwards). The dnd1 fragment call from 04_sample_qc is kept as
# dnd1_fragment_call. Fish identity is the genetically inferred individual.
load_sample_metadata <- function() {
  stop_if_missing(path_metadata, path_dnd1_status)
  status <- read_csv(path_dnd1_status, show_col_types = FALSE) %>% select(sample, dnd1_fragment_call = dnd1_status)
  read_excel(path_metadata) %>%
    filter(Clock == "longitudinal") %>%
    distinct(Sanger_new_ID, .keep_all = TRUE) %>%
    transmute(
      sample = Sanger_new_ID,
      Treatment = recode_treatment(Treatment),
      Age = as.numeric(Age),
      fish = make_fish_id(Sanger_new_ID),
      recorded_fish_ID = individual_fish_ID,
      original_tube_ID
    ) %>%
    inner_join(status, by = "sample")
}

# Tables written by stage 05 on the HPC (results/clock_benchmarking)
read_clock_table <- function(name) {
  path <- file.path(dir_bench, name)
  stop_if_missing(path)
  read_csv(path, show_col_types = FALSE)
}

# Every configuration that gave a clock, with its design options and its
# training and testing scores (median absolute error in months, Pearson r).
load_clocks <- function() {
  read_clock_table("benchmark_table.csv") %>%
    filter(status == "clock") %>%
    mutate(cpg_grouping = factor(strategy, levels = c("Cluster", "Point", "Tile")))
}

# Predicted age of every sample by the selected clock: the median over the
# repeats in which its fish was a testing fish.
load_sample_ages <- function() {
  read_clock_table("resplit_sample_ages.csv") %>%
    select(sample, predicted_age, n_repeats, filled_share) %>%
    inner_join(load_sample_metadata() %>% select(sample, Treatment, Age, fish), by = "sample") %>%
    mutate(delta_age = predicted_age - Age)
}

# Features with a non-zero coefficient in each clock, as chr, start, end.
load_selected_features <- function() {
  stop_if_missing(path_clock_coef)
  read_csv(path_clock_coef, show_col_types = FALSE) %>%
    filter(feature != "(Intercept)") %>%
    inner_join(load_clocks() %>% select(task_id, cpg_grouping), by = "task_id") %>%
    transmute(model_uid = task_id, cpg_grouping, feature = sub("^chr", "", feature)) %>%
    separate(feature, c("chr", "start", "end"), sep = ":", convert = TRUE)
}
