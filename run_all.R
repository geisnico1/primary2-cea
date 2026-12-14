# Runs the complete model: base case, deterministic analyses, PSA and value of information (about 8 minutes).
# Usage: open primary2-cea.Rproj in RStudio and source this file, or from the R model folder:  Rscript run_all.R
# The PSA is run twice: with R's own draws and with the draws of the original model v6, which reproduces the
# probabilistic results reported in the manuscript exactly.
steps <- list(c("run_base.R"), c("run_analyses.R"), c("run_psa.R"), c("run_psa.R", "--python-draws"),
              c("run_voi.R"), c("run_voi.R", "--python-draws"))
for (s in steps) {
  cat("\n==", paste(s, collapse = " "), "\n")
  status <- system2(file.path(R.home("bin"), "Rscript"), s)
  if (status != 0) stop("failed: ", paste(s, collapse = " "))
}
cat("\nAll results in results/\n")
