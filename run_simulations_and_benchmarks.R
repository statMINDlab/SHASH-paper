# Reproduces the figures in the manuscript, supplement and response letter from the provided data.
# Run from the repository root after renv::restore(). Takes about an hour.
#
# 1.1_SimulationCode.Rmd and 1.1.2_Simulation_Fitting.Rmd are not run here: they regenerate the
# simulation data and fits (many hours). To try them, set `toy <- TRUE` at the top of each file.
# The ABIDE analysis (Figures 11-13) is run separately; see ABIDE_analysis/README.md.

library(here)

files <- c(
  "1.1.1_SHASH_Demonstrations.Rmd",            # Figures 1-3
  "1.2_Simulation_Analysis.Rmd",               # Figures 6, 7, S.1, S.4-S.9
  "1.3_New_Simulation_Comparison.Rmd",         # Figures S.10, S.13, response Figures 1-3
  "02_RealDataAnalysis.Rmd",                   # Figures 8-10, S.14
  "03_Miscellaneous_Plots.Rmd",                # Figures S.11, S.12
  "04_Robust_vs_NonRobust_SHASH_Recovery.Rmd"  # Figures 4, 5, S.2, S.3
)

for (f in files) {
  message("Rendering ", f)
  rmarkdown::render(here("R", f), envir = new.env(), quiet = TRUE)
}

writeLines(capture.output(sessionInfo()), here("sessionInfo.txt"))
