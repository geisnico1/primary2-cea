# Stage C: probabilistic sensitivity analysis vs Python model (model_specification.md, section 12)
# (a) exact: R model on the Python draws; (b) R's own sampler vs theoretical moments;
# (c) statistical: R's own probabilistic analysis vs that of Python. Takes about 4 minutes.
# Needs the Python draws and per-draw results (psa_draws.csv, psa.csv; see R/reference.R).

PY_RESULTS <- REFS$results
REF <- REFS$draws

p0 <- base_params(load_life_table(file.path(ROOT, "data", "lifetable_us_male_2023.csv")))
py_sum <- jsonlite::fromJSON(file.path(PY_RESULTS, "summary.json"))$psa
X <- read_ref_csv(REF, "psa_draws.csv")
Y <- read_ref_csv(REF, "psa.csv")
R_py <- run_psa(p0, X)

testthat::test_that("(a) R model on the Python draws reproduces every draw", {
  testthat::expect_equal(nrow(R_py), 10000)
  testthat::expect_lt(max(abs(R_py$d_cost - Y$d_cost)), 1e-6)       # US$
  testthat::expect_lt(max(abs(R_py$d_qaly - Y$d_qaly)), 1e-10)
  testthat::expect_lt(max(abs(R_py$soc_qaly - Y$soc_qaly) / Y$soc_qaly), 1e-12)
  testthat::expect_lt(max(abs(R_py$pet_qaly - Y$pet_qaly) / Y$pet_qaly), 1e-12)
})

testthat::test_that("(a) probabilistic summary and CEAC equal Python summary.json and ceac.csv", {
  s <- unlist(psa_summary(R_py)); ref <- unlist(py_sum)[names(s)]
  testthat::expect_false(anyNA(ref))
  testthat::expect_lt(max(abs(s - ref) / pmax(abs(ref), 1e-12)), 1e-9)
  ce_py <- utils::read.csv(file.path(PY_RESULTS, "ceac.csv"))
  ce <- ceac_table(R_py)
  testthat::expect_equal(ce$wtp, ce_py$wtp)
  testthat::expect_equal(ce$p_pet_ce, ce_py$p_pet_ce, tolerance = 1e-12)
})

testthat::test_that("(a) probabilistic variants for the HR of undetected low-grade cancer equal Python (spec 12.1)", {
  v <- psa_hr_variants(p0, X)
  ref <- utils::read.csv(file.path(PY_RESULTS, "psa_hr_variants.csv"), check.names = FALSE)
  testthat::expect_identical(v$variant, ref$variant)
  testthat::expect_setequal(names(v), names(ref))
  for (k in setdiff(names(ref), "variant"))
    testthat::expect_lt(max(abs(v[[k]] - ref[[k]]) / pmax(abs(ref[[k]]), 1e-12)), 1e-9, label = k)
})

D <- sample_psa(p0, PSA_N, PSA_SEED_R)

testthat::test_that("(b) R sampler matches the distributions of spec 12 (moments)", {
  testthat::expect_setequal(names(D), names(X))
  z_tol <- 4.5   # about 51 parameters: |z| > 4.5 has probability < 1e-4 under correct sampling
  th <- list()
  bm <- function(m, s) { s <- min(s, 0.98 * sqrt(m * (1 - m))); c(m, s) }
  bt <- function(a, b) c(a / (a + b), sqrt(a * b / ((a + b)^2 * (a + b + 1))))
  ln <- function(m, s) c(exp(log(m) + s^2 / 2), sqrt((exp(s^2) - 1) * exp(2 * log(m) + s^2)))
  for (k in PSA_BETA_25) th[[k]] <- bm(p0[[k]], 0.25 * p0[[k]])
  th$u_base <- bm(p0$u_base, 0.03); th$u_met <- bm(p0$u_met, 0.06)
  for (k in PSA_RATES) th[[k]] <- c(p0[[k]], 0.3 * p0[[k]])
  for (k in PSA_COSTS) th[[k]] <- c(p0[[k]], 0.2 * p0[[k]])
  th$hr_as_int <- ln(p0$hr_as_int, 0.25); th$hr_und_int <- ln(p0$hr_und_int, 0.245)
  th$hr_und_low <- ln(1, 0.314)
  th$pet_p_biopsy <- bt(165, 159); th$soc_share_high <- bt(16, 35); th$pet_share_high <- bt(14, 25)
  th$soc_p_cs <- bt(51, 243); th$soc_p_ins <- bt(105, 189)
  th$pet_p_ins <- bt(46, 278)                       # never capped in practice
  th$dur_as <- c(7, 2); th$dur_post <- c(9, 3)      # clipping is negligible
  for (k in names(th)) {
    z <- (mean(D[[k]]) - th[[k]][1]) / (th[[k]][2] / sqrt(nrow(D)))
    testthat::expect_lt(abs(z), z_tol, label = paste(k, "mean"))
    testthat::expect_lt(abs(sd(D[[k]]) / th[[k]][2] - 1), 0.05, label = paste(k, "sd"))
  }
  # pet_p_cs is capped at soc_p_cs in about 3% of draws, so its mean lies slightly below Beta(39, 285)
  testthat::expect_lt(abs(mean(D$pet_p_cs) / (39 / 324) - 1), 0.015)
  testthat::expect_identical(D$hr_und_int, D$hr_und_high)
  testthat::expect_true(all(D$pet_p_cs <= D$soc_p_cs) && all(D$pet_p_ins <= D$soc_p_ins))
  testthat::expect_true(all(D$dur_as >= 1 & D$dur_as <= 20) && all(D$dur_post >= 0 & D$dur_post <= 25))
  testthat::expect_lt(abs(median(D$hr_und_low) - 1), 0.02)
})

testthat::test_that("(c) R's own probabilistic analysis agrees statistically with that of Python", {
  R_own <- run_psa(p0, D)
  z <- function(a, b) (mean(a) - mean(b)) / sqrt(var(a) / length(a) + var(b) / length(b))
  # 4 SE: the Python sample (seed 20261021) itself lies about +2.3 SE above other seeds for d_qaly
  testthat::expect_lt(abs(z(R_own$d_cost, Y$d_cost)), 4)
  testthat::expect_lt(abs(z(R_own$d_qaly, Y$d_qaly)), 4)
  for (w in c(5e4, 1e5, 1.5e5)) {
    a <- mean(R_own$d_qaly * w - R_own$d_cost > 0); b <- mean(Y$d_qaly * w - Y$d_cost > 0)
    se <- sqrt(a * (1 - a) / nrow(R_own) + b * (1 - b) / nrow(Y))
    testthat::expect_lt(abs(a - b) / se, 4, label = paste("P(CE)", w))
  }
})
