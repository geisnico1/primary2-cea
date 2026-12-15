# Value of information (stage D) -> results/
# Usage (from the R model folder):
#   Rscript run_voi.R                  R's own probabilistic analysis (run run_psa.R first) -> results/voi.csv
#   Rscript run_voi.R --python-draws   probabilistic analysis on the draws of the Python model (run_psa.R --python-draws first)
#                                                                                         -> results/voi_python_draws.csv
# About 3 minutes (21 GAM fits); needs mgcv.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
for (f in c("voi.R", "reference.R")) source(file.path("R", f), encoding = "UTF-8")

on_python <- any(c("--python-draws", "--python") %in% commandArgs(trailingOnly = TRUE))
if (on_python) {
  X <- read_ref_csv(reference_dirs(".")$draws, "psa_draws.csv")
  psa <- utils::read.csv(file.path("results", "psa_python_draws.csv"))
  f_out <- file.path("results", "voi_python_draws.csv")
} else {
  X <- utils::read.csv(file.path("results", "psa_draws.csv"))
  psa <- utils::read.csv(file.path("results", "psa.csv"))
  f_out <- file.path("results", "voi.csv")
}
v <- voi_table(psa, X)
utils::write.csv(v, f_out, row.names = FALSE)
print(format(v, digits = 3))
cat("Written to", f_out, "\n")
