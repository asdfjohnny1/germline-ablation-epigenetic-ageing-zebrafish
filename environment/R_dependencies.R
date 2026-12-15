# Installs the packages of R_dependencies.txt that are missing or do not load (R 4.5), into the personal library if the
# main one is read-only.
# Usage: Rscript environment/R_dependencies.R   (from the repository root)
source(file.path("environment", "R_dependencies.txt"))
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (file.access(.libPaths()[1], 2) != 0) {
  user_lib <- path.expand(strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep)[[1]][1])
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}
absent <- function(p) p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
missing <- absent(c(clock_packages, analysis_packages))
if (length(missing)) {
  message("Installing into ", .libPaths()[1], ": ", paste(missing, collapse = ", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, update = FALSE, ask = FALSE, force = TRUE)
}
missing <- absent(missing)
if (length(missing)) stop("Still missing: ", paste(missing, collapse = ", "), call. = FALSE)
message("All R packages are installed")
