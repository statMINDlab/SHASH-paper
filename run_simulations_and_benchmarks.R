# Reproduces the simulation and benchmark-data figures in the manuscript, supplement and response
# letter from the provided data.
# Open SHASH-paper.Rproj (or start R in the repository root), then source this file. Takes about an hour.
#
# 1.1_SimulationCode.Rmd and 1.1.2_Simulation_Fitting.Rmd are not run here: they regenerate the
# simulation data and fits (many hours). To try them, set `toy <- TRUE` at the top of each file.
# The ABIDE analysis (Figures 11-13) is not included; run it from ABIDE_analysis/ (see its README).

library(here)
here::i_am("run_simulations_and_benchmarks.R")   # stops here if R is not started in the repository

# The code needs an rrobot version whose SHASH_out has the degenerate-fit check (`max_abs_z`).
# Use the installed rrobot if it has it; otherwise install from GitHub, trying the main branch
# first and then the 0.2 branch, where the check was added.
has_degen_check <- function() {
  requireNamespace("rrobot", quietly = TRUE) &&
    "max_abs_z" %in% names(formals(rrobot::SHASH_out))
}

if (!has_degen_check()) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  for (ref in c("mandymejia/rrobot", "mandymejia/rrobot@0.2")) {
    message("The installed rrobot lacks the degenerate-fit check. Installing ", ref, " from GitHub.")
    if ("rrobot" %in% loadedNamespaces()) unloadNamespace("rrobot")
    try(remotes::install_github(ref, upgrade = "never", quiet = TRUE))
    if (has_degen_check()) break
  }
  if (!has_degen_check()) {
    stop("Could not install an rrobot version with the degenerate-fit check.", call. = FALSE)
  }
}
sha <- packageDescription("rrobot")$RemoteSha
message("Using rrobot ", packageVersion("rrobot"), if (!is.null(sha)) paste0(" (GitHub commit ", substr(sha, 1, 7), ")"))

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
