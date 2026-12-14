# Deterministic analyses of the R re-implementation (stage B) -> results/
# Usage (from the R model folder):  Rscript run_analyses.R      (needs jsonlite for summary_deterministic.json)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
for (f in c("params.R", "model.R", "scenarios.R", "analyses.R")) source(file.path("R", f), encoding = "UTF-8")

p0 <- base_params(load_life_table("data/lifetable_us_male_2023.csv"))
det <- run_deterministic(p0)
base <- compare_strategies(p0)

dir.create("results", showWarnings = FALSE)
out <- function(x, f) utils::write.csv(x, file.path("results", f), row.names = FALSE, fileEncoding = "UTF-8")
out(det$strategies, "base_case_strategies.csv")
out(det$scenarios, "scenarios.csv")
out(det$dsa, "dsa.csv")
out(det$qaly_decomposition, "qaly_decomposition.csv")
out(det$twoway, "twoway_price_detection.csv")
out(det$hr_series, "hr_series.csv")
out(det$hr_cs_series, "hr_cs_series.csv")
out(det$horizons, "horizons.csv")
out(det$ages, "ages.csv")
out(det$three_strategies, "three_strategies.csv")

summary <- list(base = fmt_result(base),
                cost_components = lapply(c(c_diag = "c_diag", c_tx0 = "c_tx0", c_as = "c_as", c_fu = "c_fu",
                                           c_tx_later = "c_tx_later", c_met = "c_met", c_eol = "c_eol",
                                           c_psafu = "c_psafu"), function(k) c(base$soc[[k]], base$pet[[k]])),
                threshold_price = as.list(det$threshold_price),
                tx_cost_breakeven = as.list(det$tx_cost_breakeven),
                dsa_min_nmb = min(det$dsa$nmb_lo, det$dsa$nmb_hi),
                hr_roots = as.list(det$hr_roots), six_month = as.list(det$six_month),
                vs_random = det$vs_random, validation = det$validation)
jsonlite::write_json(summary, file.path("results", "summary_deterministic.json"), digits = NA, auto_unbox = TRUE,
                     pretty = TRUE)

cat(sprintf("Base case: d_cost US$%.2f, d_qaly %.4f; threshold payment at US$100,000/QALY: US$%.0f\n",
            base$d_cost, base$d_qaly, det$threshold_price[["100000"]]))
ce <- sum(det$scenarios$nmb100[-1] > 0)
cat(sprintf("Scenarios cost-effective at US$100,000/QALY: %d of %d\n", ce, nrow(det$scenarios) - 1))
cat("Results written to results/\n")
