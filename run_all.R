# Runs the complete model: base case, deterministic analyses, probabilistic analysis, value of information, figures (about 6 minutes).
# Usage: open primary2-cea.Rproj in RStudio and source this file, or from the R model folder:  Rscript run_all.R
for (s in c("run_base.R", "run_analyses.R", "run_psa.R", "run_voi.R", "run_figures.R")) {
  cat("\n==", s, "\n")
  status <- system2(file.path(R.home("bin"), "Rscript"), s)
  if (status != 0) stop("failed: ", s)
}
cat("\nAll results in results/\n")
