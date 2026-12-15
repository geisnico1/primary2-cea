# Run all comparison tests against the reference results of the Python implementation.
# Usage (from the R model folder):  Rscript tests/run_tests.R [--skip-psa]
# The tests of the probabilistic analysis and value of information (stages C and D) take about 5 minutes; --skip-psa runs stages A and B only (seconds).
# Reference files: see R/reference.R.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
ROOT <- normalizePath(".")   # test_file() changes the working directory
for (f in c("params.R", "model.R", "scenarios.R", "analyses.R", "psa.R", "voi.R", "reference.R"))
  source(file.path("R", f), encoding = "UTF-8")
REFS <- reference_dirs(ROOT)
cat("Reference results:", REFS$results, "\nReference draws:  ", REFS$draws, "\n")
files <- c("test_core.R", "test_analyses.R", "test_psa.R", "test_voi.R")
if ("--skip-psa" %in% commandArgs(trailingOnly = TRUE)) files <- setdiff(files, c("test_psa.R", "test_voi.R"))
for (f in files) {
  cat("\n==", f, "\n")
  testthat::test_file(file.path("tests", f), reporter = "summary", stop_on_failure = TRUE)
}
