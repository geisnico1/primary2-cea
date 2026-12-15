# Stage A: R model core vs Python model (model_specification.md, sections 14 and 15)
# Run from the R model folder:  Rscript tests/run_tests.R

PY_RESULTS <- REFS$results
REL_TOL <- 1e-9

p0 <- base_params(load_life_table(file.path(ROOT, "data", "lifetable_us_male_2023.csv")))
base <- compare_strategies(p0)
py <- jsonlite::fromJSON(file.path(PY_RESULTS, "summary.json"))

expect_rel <- function(x, y, tol = REL_TOL, label = "") {
  denom <- max(abs(y), 1e-12)
  testthat::expect_lte(abs(x - y) / denom, tol, label = label)
}

testthat::test_that("derived costs (spec 3.7, 3.8)", {
  expect_rel(C_PET, 4180.96)
  expect_rel(C_PET_LO, 3382.98)
  expect_rel(C_PET_HI, 7443.115)
  expect_rel(C_BX_SYS, 2124.855)
  expect_rel(C_BX_TGT, 2048.788818181818)
  # pathology per specimen (scenario; base case of version 7.0)
  expect_rel(BX_PER_SPECIMEN$mean_sys, 2674.695)
  expect_rel(BX_PER_SPECIMEN$mean_tgt, 2461.377590909091)
})

testthat::test_that("state space has 56 states in the specified order", {
  S <- build_states(7, 9)
  testthat::expect_length(S, 56)
  testthat::expect_equal(S[c(1, 5, 13, 21, 22, 31, 54, 56)],
                         c("NOPCA", "LOW_AS_1", "INT_AS_1", "LOW_TX_1", "LOW_TX_2", "LOW_TX_L", "MET", "DEAD_OC"))
})

testthat::test_that("decision tree matches reference values (spec 15)", {
  ref <- list(
    SOC = c(NOPCA = 0.469387755102, LOW_AS_1 = 0.214285714286, INT_AS_1 = 0.02380952381,
            LOW_TX_1 = 0.142857142857, INT_TX_1 = 0.095238095238, HIGH_TX_1 = 0.054421768707),
    PET = c(NOPCA = 0.469387755102, LOW_UND = 0.215167548501, INT_UND = 0.04188712522,
            HIGH_UND = 0.011211892164, LOW_AS_1 = 0.085185185185, INT_AS_1 = 0.015432098765,
            LOW_TX_1 = 0.056790123457, INT_TX_1 = 0.061728395062, HIGH_TX_1 = 0.043209876543))
  for (s in names(ref)) {
    dt <- decision_tree(p0, s)
    testthat::expect_equal(sum(dt$v), 1, tolerance = 1e-14)
    for (k in names(ref[[s]])) testthat::expect_equal(dt$v[[k]], ref[[s]][[k]], tolerance = 1e-11, label = paste(s, k))
    testthat::expect_equal(sum(dt$v[setdiff(names(dt$v), names(ref[[s]]))]), 0)
  }
  testthat::expect_equal(decision_tree(p0, "SOC")$info$c_diag, 2150.520908722084, tolerance = 1e-12)
  testthat::expect_equal(decision_tree(p0, "PET")$info$c_diag, 5237.39527758995, tolerance = 1e-9)
  testthat::expect_equal(decision_tree(p0, "SOC")$dq, 0.0149757622, tolerance = 1e-9)
  testthat::expect_equal(decision_tree(p0, "PET")$dq, 0.0074950578, tolerance = 1e-9)
})

testthat::test_that("Markov trace matches reference values (spec 15)", {
  ref <- rbind(
    c(1, 0.4635987959, 0, 0.0934739661, 0.0028081303, 0, 0.012333),
    c(10, 0.3949195846, 0, 0.0007189736, 0.0117370495, 0.0119626475, 0.1579127761),
    c(39, 0.0060119625, 0, 9.942e-07, 0.0001764374, 0.0390278044, 0.9492068513),
    c(1, 0.4635987959, 0.0306170754, 0.0605849781, 0.0030287541, 0, 0.012333),
    c(10, 0.3949195846, 0.0017369348, 0.0012015895, 0.0121542329, 0.0125695508, 0.1578701447),
    c(39, 0.0060119625, 4.3e-09, 1.033e-06, 0.0001788526, 0.0403095802, 0.947952112))
  cols <- c("NOPCA", "INT_UND", "INT_TX_2", "MET", "DEAD_PCA", "DEAD_OC")
  strat <- rep(c("SOC", "PET"), each = 3)
  tr <- list(SOC = run_strategy(p0, "SOC", TRUE)$trace, PET = run_strategy(p0, "PET", TRUE)$trace)
  for (i in seq_len(nrow(ref))) {
    got <- tr[[strat[i]]][ref[i, 1] + 1, cols]
    testthat::expect_true(all(abs(got - ref[i, -1]) < 6e-11), label = paste(strat[i], "t =", ref[i, 1]))
  }
})

testthat::test_that("base case equals Python summary.json (all 29 values)", {
  got <- fmt_result(base)
  testthat::expect_setequal(names(got), names(py$base))
  for (k in names(py$base)) expect_rel(got[[k]], py$base[[k]], label = k)
})

testthat::test_that("cost components equal Python summary.json", {
  for (k in names(py$cost_components)) {
    expect_rel(base$soc[[k]], py$cost_components[[k]][1], label = paste("SOC", k))
    expect_rel(base$pet[[k]], py$cost_components[[k]][2], label = paste("PET", k))
  }
})

testthat::test_that("verification checks V1-V4, V6, E1, E2 (spec 14)", {
  # V1 identical strategies
  same <- modify(p0, pet_p_biopsy = 1, pet_p_cs = p0$soc_p_cs, pet_p_ins = p0$soc_p_ins,
                 pet_share_high = p0$soc_share_high, c_pet = 0, c_biopsy_tgt = p0$c_biopsy_sys)
  r <- compare_strategies(same)
  testthat::expect_lt(abs(r$d_cost), 1e-6)
  testthat::expect_lt(abs(r$d_qaly), 1e-9)
  # V2 trace integrity
  for (s in c("SOC", "PET")) {
    tr <- run_strategy(p0, s, TRUE)$trace
    testthat::expect_lt(max(abs(rowSums(tr) - 1)), 1e-12)
    testthat::expect_gte(min(tr), -1e-15)
  }
  # V3 cancer-free cohort reproduces life-table life expectancy
  nocan <- modify(p0, soc_p_cs = 0, soc_p_ins = 0, disc_c = 0, disc_e = 0, c_biopsy_sys = 0)
  l <- 1; le <- 0
  for (a in p0$start_age:(p0$max_age - 1)) {
    q <- p0$life_table[min(a, 100) + 1]
    le <- le + l * (1 - q / 2); l <- l * (1 - q)
  }
  testthat::expect_lt(abs(run_strategy(nocan, "SOC")$ly - le), 1e-6)
  # V4 PET payment one-to-one
  d1 <- compare_strategies(modify(p0, c_pet = 4000))$d_cost
  d2 <- compare_strategies(modify(p0, c_pet = 5000))$d_cost
  testthat::expect_lt(abs(d2 - d1 - 1000), 1e-6)
  # V6 equal detection -> equal metastases
  eq <- modify(p0, pet_p_cs = p0$soc_p_cs, pet_share_high = p0$soc_share_high, pet_p_ins = p0$soc_p_ins)
  r <- compare_strategies(eq)
  testthat::expect_lt(abs(r$pet$met - r$soc$met), 1e-12)
  # E1/E2 15-year metastasis after treatment, no competing mortality
  T0 <- disease_matrices(p0, p0$p_det_und_low, p0$p_det_und_cs)$T0
  for (st in list(c("INT_TX_1", 0.09), c("HIGH_TX_1", 0.20))) {
    v <- setNames(numeric(nrow(T0)), rownames(T0)); v[st[1]] <- 1
    met <- 0
    for (k in 1:15) { f <- v * T0; met <- met + sum(f[, "MET"]) - f["MET", "MET"]; v <- colSums(f) }
    testthat::expect_lt(abs(met - as.numeric(st[2])), 0.002)
  }
})
