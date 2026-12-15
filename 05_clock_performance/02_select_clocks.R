# Picks clocks by their training score (median absolute error of out-of-fold predictions on the training fish), and
# reports the testing scores of the picked clocks.
#   Selected clocks: the best clock of each dataset.
#   Option clocks: for each dataset and each option of each design choice, the best clock among configurations with
#   that option.
# Usage: Rscript 05_clock_performance/02_select_clocks.R   (from the repository root)
# Output (BENCH_DIR): selected_clocks.csv, option_clocks.csv

source(file.path("05_clock_performance", "00_helpers.R"))
options(width = 250)

bt <- read_benchmark()
ranked <- rank_clocks(bt)
if (!all(scope_levels %in% ranked$scope)) stop("No clock for ", paste(setdiff(scope_levels, ranked$scope), collapse = ", "))
cols <- c("scope", "task_id", "aggregation", "feature_set", "coverage", "r2_threshold", "family", "age_transform",
          "training_medae", "training_r", "testing_medae", "testing_r", "n_filtered", "n_selected", "lambda_min",
          "n_training_samples", "n_testing_samples", "filled_share_clock_training", "filled_share_clock_testing")

selected <- ranked[, .SD[1], by = scope][, ..cols][order(match(scope, scope_levels))]
fwrite(selected, file.path(out_dir, "selected_clocks.csv"))

option <- rbindlist(lapply(names(factor_defs), function(f) {
  best <- ranked[, .SD[1], by = .(scope, level = get(f))]
  n <- bt[, .(configurations = .N, clocks = sum(status == "clock")), by = .(scope, level = get(f))]
  merge(best[, c("scope", "level", setdiff(cols, "scope")), with = FALSE], n, by = c("scope", "level"))[, factor := f]
}))
setcolorder(option, c("scope", "factor", "level"))
option <- option[order(match(scope, scope_levels), match(factor, names(factor_defs)), level)]
fwrite(option, file.path(out_dir, "option_clocks.csv"))

message("Selected clocks (lowest training median absolute error per dataset, months)")
print(round_num(selected[, .(scope, feature_set, coverage, r2_threshold, family, age_transform, n_selected,
                             training_medae, training_r, testing_medae, testing_r)]))
message("\nOption clocks, training and testing median absolute error (months)")
print(round_num(dcast(option[factor != "feature_set"], factor + level ~ scope, value.var = c("training_medae", "testing_medae")), 2))
