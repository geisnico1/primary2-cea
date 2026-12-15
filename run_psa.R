# Probabilistic sensitivity analysis (stage C) -> results/
# Usage (from the R model folder):
#   Rscript run_psa.R                  R's own draws (seed 20261118)                -> results/psa*.csv, ceac.csv,
#                                      psa_hr_variants.csv (alternative assumptions for the HR of undetected cancer)
#   Rscript run_psa.R --python-draws   draws of the Python implementation (check) -> results/*_python_draws.*
# About 3 minutes; needs jsonlite.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
for (f in c("params.R", "model.R", "psa.R", "reference.R")) source(file.path("R", f), encoding = "UTF-8")

p0 <- base_params(load_life_table("data/lifetable_us_male_2023.csv"))
on_python <- "--python-draws" %in% commandArgs(trailingOnly = TRUE)
if (on_python) {
  draws <- read_ref_csv(reference_dirs(".")$draws, "psa_draws.csv")
  label <- "draws of the Python implementation (numpy seed 20261021)"
  sfx <- "_python_draws"
} else {
  draws <- sample_psa(p0, PSA_N, PSA_SEED_R)
  label <- sprintf("R draws (seed %d)", PSA_SEED_R)
  sfx <- ""
}
psa <- run_psa(p0, draws, progress = TRUE)

dir.create("results", showWarnings = FALSE)
utils::write.csv(psa, file.path("results", paste0("psa", sfx, ".csv")), row.names = FALSE)
if (!on_python) utils::write.csv(draws, file.path("results", "psa_draws.csv"), row.names = FALSE)
utils::write.csv(ceac_table(psa), file.path("results", paste0("ceac", sfx, ".csv")), row.names = FALSE)
if (!on_python) utils::write.csv(psa_hr_variants(p0, draws), file.path("results", "psa_hr_variants.csv"), row.names = FALSE)
s <- psa_summary(psa)
jsonlite::write_json(c(list(draws = label, n = nrow(draws), r_version = R.version.string), s),
                     file.path("results", paste0("summary_psa", sfx, ".json")),
                     digits = NA, auto_unbox = TRUE, pretty = TRUE)

cat(sprintf("Probabilistic analysis, %s: mean d_cost US$%.0f (95%% CrI %.0f to %.0f), mean d_qaly %.3f\n",
            label, s$mean_d_cost, s$ci_d_cost[1], s$ci_d_cost[2], s$mean_d_qaly))
cat(sprintf("P(cost-effective) at 50k / 100k / 150k: %.1f%% / %.1f%% / %.1f%%\n",
            100 * s$p_ce_50k, 100 * s$p_ce_100k, 100 * s$p_ce_150k))
