# PRIMARY2 cost-effectiveness model, R re-implementation
# Probabilistic sensitivity analysis (model_specification.md, section 12)

PSA_N <- 10000
PSA_SEED_R <- 20261118   # R's own seed; R cannot reproduce numpy draws (spec 12)

# ---- helper distributions, parameterised by mean m and SD s ----
r_beta_ms <- function(n, m, s) {
  s <- min(s, 0.98 * sqrt(m * (1 - m)))
  k <- m * (1 - m) / s^2 - 1
  rbeta(n, m * k, (1 - m) * k)
}
r_gamma_ms <- function(n, m, s) rgamma(n, shape = (m / s)^2, scale = s^2 / m)
r_lnorm_med <- function(n, m, sdlog) exp(rnorm(n, log(m), sdlog))
r_dirichlet <- function(n, alpha) {
  g <- sapply(alpha, function(a) rgamma(n, shape = a))
  g / rowSums(g)
}

PSA_BETA_25 <- c("p_infect_hosp", "p_retention", "p_ed_visit", "low_p_as", "int_p_as", "p_rp_given_tx",
                 "high_p_rp", "p_as_to_tx", "p_det_und_low", "p_det_und_cs", "du_as", "du_tx_year1_rp",
                 "du_tx_year1_rt", "du_tx_longterm", "du_adt", "du_biopsy", "du_diag", "du_infect",
                 "du_retention", "p_upgrade_late")
PSA_RATES <- c("r_met_low", "r_met_int", "r_met_high", "r_death_met")
PSA_COSTS <- c("c_pet", "c_biopsy_sys", "c_biopsy_tgt", "c_infect_hosp", "c_retention", "c_ed_visit",
               "c_as_year1", "c_as_year", "c_as_late", "c_rp", "c_rt", "c_rp_high", "c_rt_adt", "c_fu_year",
               "c_met_year", "c_eol_pca", "c_psa_fu_year")

# Draw n parameter sets (data frame, one column per parameter). Base values from p0.
sample_psa <- function(p0, n, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  d <- list()
  soc <- r_dirichlet(n, c(51, 105, 138))
  pet <- r_dirichlet(n, c(39, 46, 239))
  d$soc_p_cs <- soc[, 1]; d$soc_p_ins <- soc[, 2]
  d$pet_p_cs <- pmin(pet[, 1], soc[, 1])          # detection cannot exceed prevalence
  d$pet_p_ins <- pmin(pet[, 2], soc[, 2])
  d$pet_p_biopsy <- rbeta(n, 165, 159)
  d$soc_share_high <- rbeta(n, 16, 35)
  d$pet_share_high <- rbeta(n, 14, 25)
  for (k in PSA_BETA_25) d[[k]] <- r_beta_ms(n, p0[[k]], 0.25 * p0[[k]])
  d$u_base <- r_beta_ms(n, p0$u_base, 0.03)
  d$u_met <- r_beta_ms(n, p0$u_met, 0.06)
  d$hr_as_int <- r_lnorm_med(n, p0$hr_as_int, 0.25)
  d$hr_und_low <- exp(abs(rnorm(n, 0, 0.25)))       # half-normal on the log scale, >= 1
  hr_cs <- r_lnorm_med(n, p0$hr_und_int, 0.245)
  d$hr_und_int <- hr_cs; d$hr_und_high <- hr_cs
  for (k in PSA_RATES) d[[k]] <- r_gamma_ms(n, p0[[k]], 0.3 * p0[[k]])
  d$dur_as <- pmin(pmax(r_gamma_ms(n, 7, 2), 1), 20)
  d$dur_post <- pmin(pmax(r_gamma_ms(n, 9, 3), 0), 25)
  for (k in PSA_COSTS) d[[k]] <- r_gamma_ms(n, p0[[k]], 0.2 * p0[[k]])
  as.data.frame(d)
}

# Run the model for every row of `draws` (columns = parameter names)
run_psa <- function(p0, draws, progress = FALSE) {
  stopifnot(all(names(draws) %in% names(p0)))
  n <- nrow(draws)
  res <- matrix(NA_real_, n, 4, dimnames = list(NULL, c("d_cost", "d_qaly", "soc_qaly", "pet_qaly")))
  cols <- names(draws)
  for (i in seq_len(n)) {
    p <- p0
    p[cols] <- as.list(draws[i, , drop = TRUE])
    r <- compare_strategies(p)
    res[i, ] <- c(r$d_cost, r$d_qaly, r$soc$qaly, r$pet$qaly)
    if (progress && i %% 1000 == 0) message(i, " / ", n)
  }
  as.data.frame(res)
}

# Summary as in the Python model (quantiles type 7 = numpy linear interpolation)
psa_summary <- function(psa) {
  inb <- function(w) psa$d_qaly * w - psa$d_cost
  list(mean_d_cost = mean(psa$d_cost), mean_d_qaly = mean(psa$d_qaly),
       ci_d_cost = unname(quantile(psa$d_cost, c(0.025, 0.975), type = 7)),
       ci_d_qaly = unname(quantile(psa$d_qaly, c(0.025, 0.975), type = 7)),
       p_ce_50k = mean(inb(5e4) > 0), p_ce_100k = mean(inb(1e5) > 0), p_ce_150k = mean(inb(1.5e5) > 0),
       p_dq_pos = mean(psa$d_qaly > 0), p_dc_neg = mean(psa$d_cost < 0),
       quadrants = list(NE = mean(psa$d_qaly > 0 & psa$d_cost > 0), SE = mean(psa$d_qaly > 0 & psa$d_cost < 0),
                        NW = mean(psa$d_qaly < 0 & psa$d_cost > 0), SW = mean(psa$d_qaly < 0 & psa$d_cost < 0)))
}

ceac_table <- function(psa) {
  w <- seq(0, 300000, by = 10000)
  data.frame(wtp = w, p_pet_ce = sapply(w, function(x) mean(psa$d_qaly * x - psa$d_cost > 0)))
}
