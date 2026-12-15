# Renders every analysis stage in order and assembles the manuscript figures.
# Each notebook's HTML report is written to an html/ folder inside its stage when
# pandoc is available.
# Usage: Rscript run_all.R

stages <- c(
  "05_clock_performance/06_clock_performance.Rmd",
  "06_epigenetic_age_acceleration/01_age_acceleration.Rmd",
  "07_robust_region_methylation/01_robust_region_methylation.Rmd",
  "08_functional_context/01_functional_context.Rmd",
  "06_epigenetic_age_acceleration/02_sensitivity_analyses.Rmd",
  "09_behaviour/01_behaviour.Rmd"
)

for (rmd in stages) {
  path <- here::here(rmd)
  message("Rendering ", rmd)
  if (rmarkdown::pandoc_available()) {
    rmarkdown::render(path, output_dir = file.path(dirname(path), "html"),
                      envir = new.env(), quiet = TRUE)
  } else {
    # Without pandoc the code is run as a script; printed results go to the job log
    script <- knitr::purl(path, output = tempfile(fileext = ".R"), quiet = TRUE)
    source(script, local = new.env(), echo = TRUE, max.deparse.length = 200)
  }
}

source(here::here("10_final_manuscript_figures", "01_assemble_figures.R"))
