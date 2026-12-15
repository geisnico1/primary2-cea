# Stage D: value of information vs Python model (model_specification.md, section 13)
# Uses the Python probabilistic draws and per-draw results (see R/reference.R); the R model reproduces these per-draw
# results exactly (test_psa.R), so this file tests the VOI method only. EVPPI at US$100,000/QALY, about 1 min.

PY_RESULTS <- REFS$results
REF <- REFS$draws
X <- read_ref_csv(REF, "psa_draws.csv")
Y <- read_ref_csv(REF, "psa.csv")
py_voi <- utils::read.csv(file.path(PY_RESULTS, "voi.csv"), check.names = FALSE)
EVPPI_ABS_TOL <- 2   # US$ per man; pygam (fixed penalties) vs mgcv (REML), observed max. 1.2 (spec 13: 5)

testthat::test_that("EVPI equals Python at all WTP values", {
  for (i in seq_len(nrow(py_voi))) {
    inb <- Y$d_qaly * py_voi$wtp[i] - Y$d_cost
    testthat::expect_equal(evpi(inb), py_voi$evpi[i], tolerance = 1e-12)
  }
})

testthat::test_that("EVPPI by parameter group agrees with Python at US$100,000/QALY", {
  w <- 100000
  inb <- Y$d_qaly * w - Y$d_cost
  ref <- py_voi[py_voi$wtp == w, ]
  testthat::expect_setequal(names(EVPPI_GROUPS), setdiff(names(py_voi), c("wtp", "evpi")))
  for (g in names(EVPPI_GROUPS)) {
    e <- evppi(inb, X, EVPPI_GROUPS[[g]])
    testthat::expect_lte(abs(e - ref[[g]]), EVPPI_ABS_TOL, label = g)
    testthat::expect_lte(e, ref$evpi + 1e-9, label = paste(g, "<= EVPI"))
  }
})
