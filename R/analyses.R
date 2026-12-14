# PRIMARY2 cost-effectiveness model, R re-implementation
# Deterministic analyses (model_specification.md, section 11) and verification checks (section 14)

WTP_LIST <- c(50000, 100000, 150000)

# ---- 11.1 threshold scan payment ----
# Root of NMB_w(c_pet) on [0, hi]. Incremental cost is linear in c_pet, so the root is found to
# machine precision; uniroot with a tight tolerance also covers non-linear edge cases.
threshold_price <- function(p, wtp, hi = 20000) {
  f <- function(x) { r <- compare_strategies(modify(p, c_pet = x)); r$d_qaly * wtp - r$d_cost }
  f0 <- f(0)
  if (f0 < 0) return(0)
  fh <- f(hi)
  if (fh > 0) return(Inf)
  uniroot(f, c(0, hi), f.lower = f0, f.upper = fh, tol = 1e-10)$root
}

# ---- 11.2 QALY decomposition ----
DECREMENT_GROUPS <- list(
  "Biopsy and complications" = c("du_biopsy", "du_infect", "du_retention"),
  "Cancer diagnosis" = "du_diag",
  "Active surveillance" = "du_as",
  "First year after radical treatment" = c("du_tx_year1_rp", "du_tx_year1_rt", "du_adt"),
  "Post-recovery years 2-10" = "du_tx_longterm"
)

zero_params <- function(p, keys) { p[keys] <- 0; p }

qaly_decomposition <- function(p) {
  q <- function(pp) c(SOC = run_strategy(pp, "SOC")$qaly, PET = run_strategy(pp, "PET")$qaly)
  base <- q(p)
  surv <- q(zero_params(p, unlist(DECREMENT_GROUPS)))
  rows <- lapply(names(DECREMENT_GROUPS), function(g) {
    loss <- q(zero_params(p, DECREMENT_GROUPS[[g]])) - base
    data.frame(component = g, soc_loss = loss[["SOC"]], pet_loss = loss[["PET"]],
               contribution = loss[["SOC"]] - loss[["PET"]])
  })
  rbind(do.call(rbind, rows),
        data.frame(component = "Survival and metastatic disease (QALYs without any decrement)",
                   soc_loss = surv[["SOC"]], pet_loss = surv[["PET"]],
                   contribution = surv[["PET"]] - surv[["SOC"]]),
        data.frame(component = "Total", soc_loss = base[["SOC"]], pet_loss = base[["PET"]],
                   contribution = base[["PET"]] - base[["SOC"]]))
}

fmt_df <- function(r) as.data.frame(fmt_result(r))

# ---- 11.3 scenarios ----
scenario_table <- function(p0) {
  rows <- lapply(names(SCENARIOS), function(nm) {
    p <- SCENARIOS[[nm]](p0)
    d <- fmt_df(compare_strategies(p))
    cbind(scenario = nm, d, thr100 = threshold_price(p, 1e5), thr150 = threshold_price(p, 1.5e5))
  })
  do.call(rbind, rows)
}

# ---- 11.4 one-way sensitivity analysis ----
dsa_table <- function(p0) {
  rows <- lapply(names(DSA_RANGES), function(nm) {
    lo <- DSA_RANGES[[nm]][1]; hi <- DSA_RANGES[[nm]][2]
    rl <- compare_strategies(set_dsa_param(p0, nm, lo))
    rh <- compare_strategies(set_dsa_param(p0, nm, hi))
    data.frame(param = nm, lo = lo, hi = hi, nmb_lo = rl$nmb100, nmb_hi = rh$nmb100,
               icer_lo = rl$icer, icer_hi = rh$icer, dq_lo = rl$d_qaly, dq_hi = rh$d_qaly,
               dc_lo = rl$d_cost, dc_hi = rh$d_cost, swing = abs(rh$nmb100 - rl$nmb100))
  })
  d <- do.call(rbind, rows)
  d[order(-d$swing), ]
}

# ---- 11.5 two-way analysis ----
twoway_table <- function(p0) {
  g <- expand.grid(p_det_und_cs = c(0.15, 0.30, 0.50), c_pet = seq(1000, 8000, by = 500))
  rows <- lapply(seq_len(nrow(g)), function(i) {
    r <- compare_strategies(modify(p0, c_pet = g$c_pet[i], p_det_und_cs = g$p_det_und_cs[i]))
    data.frame(c_pet = g$c_pet[i], p_det_und_cs = g$p_det_und_cs[i], icer = r$icer, nmb100 = r$nmb100,
               d_qaly = r$d_qaly, d_cost = r$d_cost)
  })
  do.call(rbind, rows)
}

# ---- 11.6 hazard-ratio analyses ----
set_hr_low <- function(p, h) modify(p, hr_und_low = h)
set_hr_cs <- function(p, h) modify(p, hr_und_int = h, hr_und_high = h)

hr_root <- function(p0, setter, key, lo, hi) {
  f <- function(h) compare_strategies(setter(p0, h))[[key]]
  a <- f(lo); b <- f(hi)
  if (a * b > 0) return(NA_real_)
  uniroot(f, c(lo, hi), f.lower = a, f.upper = b, tol = 1e-12)$root
}

hr_series <- function(p0, setter, hrs, with_thr150) {
  rows <- lapply(hrs, function(h) {
    p <- setter(p0, h); r <- compare_strategies(p)
    d <- data.frame(hr = h, d_cost = r$d_cost, d_qaly = r$d_qaly, icer = r$icer, nmb100 = r$nmb100,
                    thr100 = threshold_price(p, 1e5))
    if (with_thr150) d$thr150 <- threshold_price(p, 1.5e5)
    d$d_met <- r$pet$met - r$soc$met
    d
  })
  do.call(rbind, rows)
}

# ---- 11.7 six-month window, horizons, starting ages ----
six_month <- function(p, strategy) {
  dt <- decision_tree(p, strategy)
  v <- dt$v
  F6_RP <- (0.33 * 2 + 0.23 * 4) / (0.33 * 2 + 0.23 * 10)
  F6_RT <- (0.27 * 2 + 0.22 * 4) / (0.27 * 2 + 0.22 * 10)
  as_share <- v[["LOW_AS_1"]] + v[["INT_AS_1"]]
  lowint_tx <- v[["LOW_TX_1"]] + v[["INT_TX_1"]]
  high_tx <- v[["HIGH_TX_1"]]
  undiag <- sum(v[c("NOPCA", "LOW_UND", "INT_UND", "HIGH_UND")])
  r <- p$p_rp_given_tx
  d_lowint <- r * p$du_tx_year1_rp * F6_RP + (1 - r) * p$du_tx_year1_rt * F6_RT
  d_high <- p$high_p_rp * p$du_tx_year1_rp * F6_RP +
    (1 - p$high_p_rp) * (p$du_tx_year1_rt * F6_RT + 0.5 * p$du_adt)
  cost <- dt$cost + 0.5 * as_share * p$c_as_year1 + 0.5 * undiag * p$c_psa_fu_year
  qloss <- dt$dq + lowint_tx * d_lowint + high_tx * d_high + 0.5 * as_share * p$du_as
  if (p$mult_decrements) qloss <- qloss * u_age(p, p$start_age)
  c(cost = cost, qloss = qloss)
}

horizon_table <- function(p0) {
  s <- six_month(p0, "SOC"); e <- six_month(p0, "PET")
  six <- data.frame(horizon = "6 months", soc_cost = s[["cost"]], pet_cost = e[["cost"]],
                    d_cost = e[["cost"]] - s[["cost"]], d_qaly = s[["qloss"]] - e[["qloss"]], icer = NA_real_,
                    nmb100 = (s[["qloss"]] - e[["qloss"]]) * 1e5 - (e[["cost"]] - s[["cost"]]),
                    soc_met = 0, pet_met = 0, soc_pcad = 0, pet_pcad = 0)
  rows <- lapply(list(c("2 years", 2), c("5 years", 5), c("10 years", 10), c("20 years", 20),
                      c("Lifetime", NA)), function(h) {
    yrs <- as.numeric(h[2])
    p <- modify(p0, max_age = if (is.na(yrs)) 100 else p0$start_age + yrs)
    cbind(horizon = h[1], fmt_df(compare_strategies(p)))
  })
  list(six_month = c(soc_cost = s[["cost"]], pet_cost = e[["cost"]], soc_qloss = s[["qloss"]],
                     pet_qloss = e[["qloss"]]),
       table = merge_rows(six, do.call(rbind, rows)))
}

# rbind with missing columns filled by NA (column order of the first, then new columns)
merge_rows <- function(a, b) {
  cols <- union(names(a), names(b))
  for (k in setdiff(cols, names(a))) a[[k]] <- NA
  for (k in setdiff(cols, names(b))) b[[k]] <- NA
  rbind(a[cols], b[cols])
}

age_table <- function(p0) {
  rows <- lapply(c(55, 61, 65, 70, 75), function(a) {
    p <- modify(p0, start_age = a)
    cbind(start_age = a, fmt_df(compare_strategies(p)), thr100 = threshold_price(p, 1e5))
  })
  do.call(rbind, rows)
}

# ---- 11.8 additional strategies ----
random_triage <- function(p) {
  b <- p$pet_p_biopsy
  modify(p, c_pet = 0, pet_p_cs = b * p$soc_p_cs, pet_p_ins = b * p$soc_p_ins,
         pet_share_high = p$soc_share_high, c_biopsy_tgt = p$c_biopsy_sys)
}
deferral <- function(p) modify(p, pet_p_biopsy = 0, pet_p_cs = 0, pet_p_ins = 0, c_pet = 0)

three_strategies <- function(p, label) {
  runs <- list("Systematic biopsy" = run_strategy(p, "SOC"),
               "PSMA PET/CT pathway" = run_strategy(p, "PET"),
               "Random selection for biopsy (hypothetical)" = run_strategy(random_triage(p), "PET"),
               "No immediate biopsy (exploratory)" = run_strategy(deferral(p), "PET"))
  do.call(rbind, lapply(names(runs), function(nm) {
    r <- runs[[nm]]
    data.frame(scenario = label, strategy = nm, cost = r$cost, qaly = r$qaly, ly = r$ly, met = r$met,
               pca_death = r$pca_death, biopsies = r$n_bx, nmb100 = r$qaly * 1e5 - r$cost)
  }))
}

three_strategy_table <- function(p0) {
  no_loss <- modify(p0, du_as = 0, du_tx_longterm = 0, du_tx_year1_rp = 0, du_tx_year1_rt = 0, du_adt = 0,
                    du_biopsy = 0, du_diag = 0, du_infect = 0, du_retention = 0)
  rbind(three_strategies(p0, "Base case"),
        three_strategies(modify(p0, p_det_und_cs = 0.065), "Missed csPCa diagnosed 6.5 %/year"),
        three_strategies(set_hr_cs(p0, 3), "HR 3.0 for missed csPCa"),
        three_strategies(modify(set_hr_cs(p0, 3), p_det_und_cs = 0.065, p_upgrade_late = 0.5),
                         "HR 3.0, 6.5 %/year detection and 50 % upgrading"),
        three_strategies(no_loss, "No utility loss from biopsy, diagnosis, surveillance or treatment"),
        three_strategies(set_hr_low(p0, 1 / 0.63), "Undetected low-grade cancer: pooled PIVOT HR 1.59"))
}

vs_random <- function(p0) {
  rp <- run_strategy(p0, "PET"); rr <- run_strategy(random_triage(p0), "PET")
  dq <- rp$qaly - rr$qaly; dc <- rp$cost - rr$cost
  list(d_cost = dc, d_qaly = dq, icer = if (dq != 0) dc / dq else NA_real_,
       pet_value_100k = p0$c_pet + dq * 1e5 - dc,
       rnd_det_cs = p0$pet_p_biopsy * p0$soc_p_cs, rnd_det_ins = p0$pet_p_biopsy * p0$soc_p_ins)
}

# ---- 11.10 absolute results per strategy ----
strategy_table <- function(p) {
  r <- compare_strategies(p); u <- compare_strategies(modify(p, disc_c = 0, disc_e = 0))
  one <- function(a, b) c(cost = a$cost, qaly = a$qaly, ly = a$ly, cost_undisc = b$cost, qaly_undisc = b$qaly,
                          ly_undisc = b$ly, met = a$met, pca_death = a$pca_death, biopsies_initial = a$n_bx,
                          det_cs = a$det_cs, det_ins = a$det_ins, treated_now = a$treated_now,
                          tx_later = a$tx_later, late_diag = a$late_diag)
  s <- one(r$soc, u$soc); e <- one(r$pet, u$pet)
  data.frame(strategy = c("Systematic biopsy", "PSMA PET/CT pathway", "Difference"), rbind(s, e, e - s),
             row.names = NULL)
}

# ---- 11.11 break-even treatment cost ----
tx_cost_breakeven <- function(p, extra = character(0)) {
  keys <- c(TX_COSTS, extra)
  f <- function(k) { q <- p; q[keys] <- lapply(p[keys], function(v) k * v); compare_strategies(q)$d_cost }
  if (f(0) * f(2) > 0) return(NA_real_)
  uniroot(f, c(0, 2), tol = 1e-13)$root
}

# ---- section 14: verification checks not covered by stage A ----
validation_extra <- function(p0) {
  # V5
  mets <- sapply(c(1, 1.59, 2, 3, 5), function(h) run_strategy(set_hr_cs(p0, h), "PET")$met)
  mets_soc <- sapply(c(1, 5), function(h) run_strategy(set_hr_cs(p0, h), "SOC")$met)
  # V7
  dec <- qaly_decomposition(p0)
  # E3: men starting AS at age 61, cumulative AS -> TX within 15 years, with competing mortality
  mats <- disease_matrices(p0, p0$p_det_und_low, p0$p_det_und_cs)
  S <- rownames(mats$T0); alive <- which(!startsWith(S, "DEAD"))
  v <- setNames(numeric(length(S)), S); v["LOW_AS_1"] <- 1
  as_i <- grep("_AS_", S); tx_i <- grep("_TX_", S); treated <- 0
  for (t in 0:14) {
    f <- v * with_mortality(mats$T0, p0$life_table[min(p0$start_age + t, 100) + 1], alive)
    treated <- treated + sum(f[as_i, tx_i]); v <- colSums(f)
  }
  # E6: diagnoses of missed csPCa among PET-arm men without an initial diagnosis, 3 and 5 years
  v <- run_strategy(p0, "PET", TRUE)$trace[1, ]
  nodiag0 <- sum(v[c("NOPCA", "LOW_UND", "INT_UND", "HIGH_UND")])
  cum <- 0; cums <- numeric(5)
  for (t in 1:5) {
    f <- v * with_mortality(mats$T0, p0$life_table[min(p0$start_age + t - 1, 100) + 1], alive)
    cum <- cum + sum(f["INT_UND", c("INT_AS_1", "INT_TX_1", "HIGH_TX_1")]) + f["HIGH_UND", "HIGH_TX_1"]
    cums[t] <- cum / nodiag0; v <- colSums(f)
  }
  list(V5_pet_met = mets, V5_soc_met = mets_soc,
       V7_total = dec$contribution[dec$component == "Total"],
       V7_parts = sum(dec$contribution[dec$component != "Total"]),
       E3_treated_15y = treated,
       E4_median_years = log(0.5) / log(0.75),
       E5_icer_prive = compare_strategies(SCENARIOS[["HRs as in Privé et al. (1.85 / 2.38 / 2.70)"]](p0))$icer,
       E6_3y = cums[3], E6_5y = cums[5])
}

# ---- all deterministic analyses (stage B) ----
run_deterministic <- function(p0) {
  hz <- horizon_table(p0)
  hl <- function(k) hr_root(p0, set_hr_low, k, 1, 3)
  hc <- function(k) hr_root(p0, set_hr_cs, k, 1, 20)
  list(
    threshold_price = setNames(sapply(WTP_LIST, function(w) threshold_price(p0, w)),
                               format(WTP_LIST, scientific = FALSE, trim = TRUE)),
    strategies = strategy_table(p0),
    tx_cost_breakeven = c(episode = tx_cost_breakeven(p0), episode_and_followup = tx_cost_breakeven(p0, "c_fu_year")),
    qaly_decomposition = qaly_decomposition(p0),
    scenarios = scenario_table(p0),
    dsa = dsa_table(p0),
    twoway = twoway_table(p0),
    hr_roots = c(hr_low_nmb_zero = hl("nmb100"), hr_low_dqaly_zero = hl("d_qaly"),
                 hr_cs_nmb_zero = hc("nmb100"), hr_cs_dqaly_zero = hc("d_qaly")),
    hr_series = hr_series(p0, set_hr_low, c(1.0, 1.25, 1.5, 1.85, 2.0, 2.5, 3.0), TRUE),
    hr_cs_series = hr_series(p0, set_hr_cs, c(1.0, 1.25, 1 / 0.63, 2.0, 2.5, 2.56, 3.0), FALSE),
    horizons = hz$table, six_month = hz$six_month,
    ages = age_table(p0),
    three_strategies = three_strategy_table(p0),
    vs_random = vs_random(p0),
    validation = validation_extra(p0)
  )
}
