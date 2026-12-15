# Stops with a list of the R packages that are missing or do not load.
# Usage: Rscript environment/check_r_packages.R [clock]   (from the repository root)
#   clock checks only the packages of the clock jobs; without it every package is checked

source(file.path("environment", "R_dependencies.txt"))
packages <- if (identical(commandArgs(trailingOnly = TRUE), "clock")) clock_packages else c(clock_packages, analysis_packages)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing R packages: ", paste(missing, collapse = ", "), "\nInstall with: Rscript environment/R_dependencies.R", call. = FALSE)
}
message("All ", length(packages), " R packages are installed")
