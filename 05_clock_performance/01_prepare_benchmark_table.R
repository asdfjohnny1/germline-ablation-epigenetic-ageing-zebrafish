# Adds the design factors to every configuration and counts the configurations without a clock by dataset and option.
# Usage: Rscript 05_clock_performance/01_prepare_benchmark_table.R   (from the repository root)
# Output (BENCH_DIR): benchmark_table.csv (every configuration), no_clock_counts.csv

source(file.path("05_clock_performance", "00_helpers.R"))
options(width = 200)

bt <- add_design(fread(collated("clock_summary.csv"), colClasses = list(character = "r2_threshold")))
bt <- bt[order(match(scope, scope_levels), task_id)]
fwrite(bt, file.path(out_dir, "benchmark_table.csv"))

expected <- prod(lengths(lapply(factor_defs[c("feature_set", "coverage", "r2_threshold", "family", "age_transform")], `[[`, "levels")))
per_scope <- bt[, .(configurations = .N, clocks = sum(status == "clock"), no_clock = sum(status == "no clock")), by = scope]
message("Configurations per dataset (", expected, " expected)")
print(per_scope)
if (any(per_scope$configurations != expected)) warning("Some datasets do not have all ", expected, " configurations")

counts <- rbindlist(lapply(names(factor_defs), function(f) {
  bt[, .(configurations = .N, no_clock = sum(status == "no clock")), by = .(scope, level = get(f))][, factor := f]
}))
counts <- counts[, .(scope, factor, level, configurations, no_clock, no_clock_share = no_clock / configurations)]
counts <- counts[order(match(scope, scope_levels), match(factor, names(factor_defs)))]
fwrite(counts, file.path(out_dir, "no_clock_counts.csv"))
message("\nConfigurations without a clock, by option (all datasets)")
print(round_num(counts[, .(no_clock = sum(no_clock), configurations = sum(configurations)), by = .(factor, level)][no_clock > 0]))
if (any(bt$status == "no clock")) {
  message("\nReasons")
  print(bt[status == "no clock", .N, by = .(scope, reason = sub(" [0-9]+$", "", reason))])
}
