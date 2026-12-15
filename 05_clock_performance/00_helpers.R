# Paths, design factors and table readers shared by the stage 05 scripts. Sourced from the repository root.

suppressPackageStartupMessages(library(data.table))

collated_dir <- Sys.getenv("COLLATED_DIR", file.path(Sys.getenv("DATA_ROOT"), "clock_fitting", "collated"))
out_dir <- Sys.getenv("BENCH_DIR", file.path(Sys.getenv("RESULTS_DIR", "results"), "clock_benchmarking"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

need <- function(path, producer) {
  if (!file.exists(path)) stop("Missing ", path, " (written by ", producer, ")", call. = FALSE)
  path
}
collated <- function(name) need(file.path(collated_dir, name), "03_combine_results/01_collate_cv_fits.R")
benchmark_path <- function(name, producer) need(file.path(out_dir, name), producer)

scope_levels <- "Longitudinal_fin"
scope_labels <- "Longitudinal caudal fin"

tile_widths  <- c(50, 100, 500, 1000, 2000, 5000, 25000)
cluster_gaps <- c(50, 100, 500, 750, 1000, 1500, 2000, 3000, 5000, 22500)
feature_set_levels <- c("Single CpG", paste("Cluster", cluster_gaps), paste("Tile, RRBS-wide", tile_widths),
                        paste("Tile, CpG islands", tile_widths))

# Design factors: stored values, labels shown on plots and an axis title
factor_defs <- list(
  aggregation   = list(title = "CpG aggregation",
                       levels = c("Single CpG", "Cluster", "Tile, RRBS-wide", "Tile, CpG islands"),
                       labels = c("Single CpG", "Cluster", "Tile, RRBS-wide", "Tile, CpG islands")),
  feature_set   = list(title = "Feature set (bp)", levels = feature_set_levels, labels = feature_set_levels),
  coverage      = list(title = "Minimum read coverage",
                       levels = c("min5", "min10", "min20"), labels = c("5", "10", "20")),
  r2_threshold  = list(title = "R-squared filter",
                       levels = c("nofilter", "0.05", "0.1", "0.2", "0.3"), labels = c("None", "0.05", "0.1", "0.2", "0.3")),
  family        = list(title = "Penalty",
                       levels = c("lasso", "elastic_net"), labels = c("Lasso", "Elastic net")),
  age_transform = list(title = "Age transformation",
                       levels = c("none", "log", "horvath_3", "horvath_6", "horvath_12"),
                       labels = c("Untransformed", "Log", "Horvath 3 mo", "Horvath 6 mo", "Horvath 12 mo"))
)

# Design factors from the stage 02 setting string (Point min10, Tile cpgisland_100bp_min5, Cluster eps50_min10)
add_design <- function(d) {
  d[, coverage := sub("^.*_", "", setting)]
  d[, size_bp := NA_real_]
  d[strategy == "Tile", size_bp := as.numeric(sub("^.*_([0-9]+)bp_.*$", "\\1", setting))]
  d[strategy == "Cluster", size_bp := as.numeric(sub("^eps([0-9]+)_.*$", "\\1", setting))]
  d[, aggregation := fcase(strategy == "Point", "Single CpG", strategy == "Cluster", "Cluster",
                           grepl("^cpgisland", setting), "Tile, CpG islands", default = "Tile, RRBS-wide")]
  d[, feature_set := fifelse(is.na(size_bp), aggregation, paste(aggregation, size_bp))]
  d[]
}

# Reads a stage 05 table with the design factors as ordered factors
read_bench <- function(name, producer) {
  d <- fread(benchmark_path(name, producer), colClasses = list(character = c("r2_threshold", "coverage")))
  d[, scope_label := factor(scope, scope_levels, scope_labels)]
  for (f in intersect(names(factor_defs), names(d))) set(d, j = f, value = factor(d[[f]], factor_defs[[f]]$levels))
  d
}
read_benchmark <- function() read_bench("benchmark_table.csv", "05_clock_performance/01_prepare_benchmark_table.R")

# Clocks ordered from best to worst training score (median absolute error of out-of-fold predictions). Ties go to the
# higher training Pearson r, then to the option listed first for each design choice.
rank_clocks <- function(d) {
  d[status == "clock"][order(round(training_medae, 9), -round(training_r, 9), as.integer(feature_set), as.integer(coverage),
                             as.integer(r2_threshold), as.integer(family), as.integer(age_transform))]
}

round_num <- function(d, digits = 3) d[, lapply(.SD, function(x) if (is.double(x)) round(x, digits) else x)]
