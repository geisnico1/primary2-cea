# Stage B: deterministic analyses vs Python model v7 (model_specification.md, sections 11 and 14)
# Run from the R model folder:  Rscript tests/run_tests.R

PY_RESULTS <- REFS$results
REL_TOL <- 1e-9
THR_ABS_TOL <- 1.0   # Python finds threshold payments with Brent's method, xtol = US$1 (spec 11.1)

p0 <- base_params(load_life_table(file.path(ROOT, "data", "lifetable_us_male_2023.csv")))
det <- run_deterministic(p0)
py <- jsonlite::fromJSON(file.path(PY_RESULTS, "summary.json"))
read_py <- function(f) utils::read.csv(file.path(PY_RESULTS, f), check.names = FALSE, encoding = "UTF-8")

# largest relative difference (absolute where the reference is ~0); Inf/NA must match exactly
max_rel_diff <- function(x, y) {
  stopifnot(length(x) == length(y))
  same_special <- (is.na(x) & is.na(y)) | (is.infinite(x) & is.infinite(y) & sign(x) == sign(y))
  bad_special <- xor(is.na(x), is.na(y)) | xor(is.infinite(x), is.infinite(y))
  if (any(bad_special & !same_special)) return(Inf)
  ok <- !(is.na(x) | is.na(y) | is.infinite(x) | is.infinite(y))
  if (!any(ok)) return(0)
  max(abs(x[ok] - y[ok]) / pmax(abs(y[ok]), 1e-12))
}

# compare numeric columns of R vs Python table, rows matched by `key`
expect_table <- function(r, pyt, key, thr_cols = character(0), label = "") {
  testthat::expect_setequal(as.character(r[[key]]), as.character(pyt[[key]]))
  r <- r[match(as.character(pyt[[key]]), as.character(r[[key]])), , drop = FALSE]
  num <- setdiff(names(pyt)[sapply(pyt, is.numeric)], key)
  testthat::expect_true(all(num %in% names(r)), label = paste(label, "columns"))
  for (k in setdiff(num, thr_cols)) {
    testthat::expect_lte(max_rel_diff(as.numeric(r[[k]]), pyt[[k]]), REL_TOL, label = paste(label, k))
  }
  for (k in thr_cols) {
    x <- r[[k]]; y <- pyt[[k]]
    testthat::expect_identical(is.infinite(x), is.infinite(y), label = paste(label, k, "Inf"))
    fin <- is.finite(y)
    testthat::expect_lte(max(c(0, abs(x[fin] - y[fin]))), THR_ABS_TOL, label = paste(label, k))
  }
}

testthat::test_that("threshold payments (spec 11.1)", {
  for (w in names(py$threshold_price))
    testthat::expect_lte(abs(det$threshold_price[[w]] - py$threshold_price[[w]]), THR_ABS_TOL, label = w)
  # closed form: c_pet + NMB_w / pet_p_scan
  base <- compare_strategies(p0)
  testthat::expect_equal(det$threshold_price[["100000"]], p0$c_pet + base$nmb100, tolerance = 1e-9)
})

testthat::test_that("absolute results per strategy and break-even treatment cost (spec 11.10, 11.11)", {
  expect_table(det$strategies, read_py("base_case_strategies.csv"), "strategy", label = "strategies")
  for (k in names(py$tx_cost_breakeven))
    testthat::expect_lte(abs(det$tx_cost_breakeven[[k]] - py$tx_cost_breakeven[[k]]), 1e-9, label = k)
})

testthat::test_that("QALY decomposition (spec 11.2)", {
  expect_table(det$qaly_decomposition, read_py("qaly_decomposition.csv"), "component", label = "decomp")
})

testthat::test_that("43 scenarios plus base case (spec 11.3)", {
  pyt <- read_py("scenarios.csv")
  testthat::expect_equal(nrow(det$scenarios), 44)
  testthat::expect_identical(det$scenarios$scenario, pyt$scenario)   # names and order
  expect_table(det$scenarios, pyt, "scenario", thr_cols = c("thr100", "thr150"), label = "scenarios")
})

testthat::test_that("one-way sensitivity analysis (spec 11.4)", {
  pyt <- read_py("dsa.csv")
  expect_table(det$dsa, pyt, "param", label = "dsa")
  testthat::expect_identical(det$dsa$param, pyt$param)   # same order by swing
  testthat::expect_lte(abs(min(det$dsa$nmb_lo, det$dsa$nmb_hi) - py$dsa_min_nmb) / abs(py$dsa_min_nmb), REL_TOL)
})

testthat::test_that("two-way analysis (spec 11.5)", {
  pyt <- read_py("twoway_price_detection.csv")
  key <- function(d) paste(d$c_pet, d$p_det_und_cs)
  r <- det$twoway; r$key <- key(r); pyt$key <- key(pyt)
  expect_table(r, pyt, "key", label = "twoway")
})

testthat::test_that("hazard-ratio roots and series (spec 11.6)", {
  for (k in names(det$hr_roots))
    testthat::expect_lte(abs(det$hr_roots[[k]] - py[[k]]) / py[[k]], 1e-9, label = k)
  expect_table(det$hr_series, read_py("hr_series.csv"), "hr", thr_cols = c("thr100", "thr150"), label = "hr_low")
  expect_table(det$hr_cs_series, read_py("hr_cs_series.csv"), "hr", thr_cols = "thr100", label = "hr_cs")
})

testthat::test_that("time horizons, six-month window and starting ages (spec 11.7)", {
  expect_table(det$horizons, read_py("horizons.csv"), "horizon", label = "horizons")
  for (k in names(py$six_month))
    testthat::expect_lte(abs(det$six_month[[k]] - py$six_month[[k]]) / abs(py$six_month[[k]]), REL_TOL, label = k)
  expect_table(det$ages, read_py("ages.csv"), "start_age", thr_cols = "thr100", label = "ages")
})

testthat::test_that("additional strategies (spec 11.8)", {
  pyt <- read_py("three_strategies.csv")
  key <- function(d) paste(d$scenario, d$strategy, sep = " | ")
  r <- det$three_strategies; r$key <- key(r); pyt$key <- key(pyt)
  expect_table(r, pyt, "key", label = "three")
  for (k in names(py$vs_random))
    testthat::expect_lte(abs(det$vs_random[[k]] - py$vs_random[[k]]) / abs(py$vs_random[[k]]), REL_TOL, label = k)
})

testthat::test_that("verification checks V5, V7, E3-E6 (spec 14)", {
  v <- det$validation
  pyv <- read_py("validation.csv")
  res <- function(id) pyv$result[startsWith(pyv$check, id)]
  # V5: monotone and reference arm unaffected; values as printed by Python
  testthat::expect_true(all(diff(v$V5_pet_met) > 0))
  testthat::expect_lt(abs(diff(v$V5_soc_met)), 1e-12)
  testthat::expect_identical(
    paste0(paste(sprintf("%.2f", v$V5_pet_met * 1000), collapse = ", "),
           sprintf(" per 1,000; reference %.2f vs %.2f", v$V5_soc_met[1] * 1000, v$V5_soc_met[2] * 1000)),
    res("V5"))
  testthat::expect_lt(abs(v$V7_total - v$V7_parts), 1e-9)
  testthat::expect_identical(sprintf("%.1f %%", v$E3_treated_15y * 100), res("E3"))
  testthat::expect_identical(sprintf("%.2f years", v$E4_median_years), res("E4"))
  testthat::expect_identical(sprintf("ICER US$%s/QALY", fmt_usd0(v$E5_icer_prive)), res("E5"))
  testthat::expect_identical(sprintf("%.1f %% / %.1f %%", v$E6_3y * 100, v$E6_5y * 100), res("E6"))
})
