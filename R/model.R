# PRIMARY2 cost-effectiveness model, R re-implementation
# Model engine, written from model_specification.md (sections 2 and 4-10)

u_age <- function(p, a) max(0, p$u_base - p$u_age_decline_per_year * max(0, a - 65))
n_as <- function(p) as.integer(max(1, round(p$dur_as)))      # da
n_post <- function(p) as.integer(max(0, round(p$dur_post)))  # dp

# ---- section 5: states ----
build_states <- function(da, dp) {
  s <- c("NOPCA", "LOW_UND", "INT_UND", "HIGH_UND")
  for (g in c("LOW", "INT")) s <- c(s, paste0(g, "_AS_", seq_len(da)), paste0(g, "_AS_L"))
  for (g in c("LOW", "INT", "HIGH")) s <- c(s, paste0(g, "_TX_", seq_len(dp + 1)), paste0(g, "_TX_L"))
  c(s, "MET", "DEAD_PCA", "DEAD_OC")
}

state_groups <- function(S) {
  list(AS = grep("_AS_", S), TX = grep("_TX_", S),
       UNDIAG = match(c("NOPCA", "LOW_UND", "INT_UND", "HIGH_UND"), S),
       ALIVE = which(!startsWith(S, "DEAD")))
}

# ---- section 3.6: derived treatment quantities ----
tx_quantities <- function(p) {
  r <- p$p_rp_given_tx
  list(lowint_c = r * p$c_rp + (1 - r) * p$c_rt,
       high_c = p$high_p_rp * p$c_rp_high + (1 - p$high_p_rp) * p$c_rt_adt,
       lowint_du1 = r * p$du_tx_year1_rp + (1 - r) * p$du_tx_year1_rt,
       high_du1 = p$high_p_rp * p$du_tx_year1_rp + (1 - p$high_p_rp) * (p$du_tx_year1_rt + p$du_adt))
}

# ---- section 4: decision tree ----
decision_tree <- function(p, strategy) {
  S <- build_states(n_as(p), n_post(p))
  tx <- tx_quantities(p)
  prev_cs <- if (p$prev_cs < 0) p$soc_p_cs else p$prev_cs
  prev_high <- prev_cs * p$soc_share_high
  prev_int <- prev_cs - prev_high
  prev_ins <- if (p$prev_ins < 0) p$soc_p_ins else p$prev_ins

  if (strategy == "SOC") {
    n_bx <- p$soc_p_biopsy
    det_cs <- p$soc_p_cs; det_ins <- p$soc_p_ins
    det_high <- det_cs * p$soc_share_high
    cost <- n_bx * p$c_biopsy_sys
    dq <- 0
  } else if (strategy == "PET") {
    n_bx <- p$pet_p_biopsy
    det_cs <- p$pet_p_cs; det_ins <- p$pet_p_ins
    det_high <- min(det_cs * p$pet_share_high, prev_high)
    cost <- p$pet_p_scan * p$c_pet + n_bx * p$c_biopsy_tgt
    dq <- p$du_pet_wait
  } else stop("unknown strategy: ", strategy)
  det_int <- det_cs - det_high

  cost <- cost + n_bx * (p$p_infect_hosp * p$c_infect_hosp + p$p_retention * p$c_retention +
                           p$p_ed_visit * p$c_ed_visit)
  dq <- dq + n_bx * (p$du_biopsy + p$p_infect_hosp * p$du_infect + p$p_retention * p$du_retention)
  dq <- dq + (det_cs + det_ins) * p$du_diag
  c_diag <- cost

  v <- setNames(numeric(length(S)), S)
  v["LOW_AS_1"] <- det_ins * p$low_p_as
  v["LOW_TX_1"] <- det_ins * (1 - p$low_p_as)
  v["LOW_UND"] <- max(0, prev_ins - det_ins)
  v["INT_AS_1"] <- det_int * p$int_p_as
  v["INT_TX_1"] <- det_int * (1 - p$int_p_as)
  v["INT_UND"] <- max(0, prev_int - det_int)
  v["HIGH_TX_1"] <- det_high
  v["HIGH_UND"] <- max(0, prev_high - det_high)
  v["NOPCA"] <- 1 - sum(v)

  cost <- cost + (v[["LOW_TX_1"]] + v[["INT_TX_1"]]) * tx$lowint_c + v[["HIGH_TX_1"]] * tx$high_c

  list(v = v, cost = cost, dq = dq,
       info = list(c_diag = c_diag, c_tx0 = cost - c_diag, n_bx = n_bx,
                   n_infect = n_bx * p$p_infect_hosp,
                   det_cs = det_cs, det_ins = det_ins, det_int = det_int, det_high = det_high,
                   prev_cs = prev_cs,
                   und_cs = v[["INT_UND"]] + v[["HIGH_UND"]], und_ins = v[["LOW_UND"]],
                   treated_now = v[["LOW_TX_1"]] + v[["INT_TX_1"]] + v[["HIGH_TX_1"]],
                   avoided_bx = if (strategy == "PET") 1 - n_bx else 0))
}

# ---- section 6: disease matrix T0 (no other-cause mortality) and event matrix Te0 ----
# Te0: moves to non-absorbing targets are redirected to the origin state (section 7).
disease_matrices <- function(p, d_low, d_cs) {
  da <- n_as(p); dp <- n_post(p)
  S <- build_states(da, dp)
  n <- length(S)
  T0 <- matrix(0, n, n, dimnames = list(S, S))
  Te0 <- T0
  event_targets <- c("MET", "DEAD_PCA", "DEAD_OC")

  set_row <- function(from, moves, stay = from) {
    tot <- sum(moves)
    if (tot > 1) { moves <- moves / tot; tot <- 1 }
    for (to in names(moves)) {
      T0[from, to] <<- T0[from, to] + moves[[to]]
      tgt <- if (to %in% event_targets) to else from
      Te0[from, tgt] <<- Te0[from, tgt] + moves[[to]]
    }
    T0[from, stay] <<- T0[from, stay] + (1 - tot)
    Te0[from, from] <<- Te0[from, from] + (1 - tot)
  }

  m <- c(LOW = p_from_rate(p$r_met_low), INT = p_from_rate(p$r_met_int), HIGH = p_from_rate(p$r_met_high))
  m_as <- c(LOW = m[["LOW"]], INT = p_from_rate(p$r_met_int * p$hr_as_int))
  up <- p$p_upgrade_late

  set_row("NOPCA", numeric(0))
  set_row("LOW_UND", c(LOW_AS_1 = d_low * p$low_p_as, LOW_TX_1 = d_low * (1 - p$low_p_as),
                       MET = p_from_rate(p$r_met_low * p$hr_und_low)))
  set_row("INT_UND", c(INT_AS_1 = d_cs * (1 - up) * p$int_p_as,
                       INT_TX_1 = d_cs * (1 - up) * (1 - p$int_p_as),
                       HIGH_TX_1 = d_cs * up,
                       MET = p_from_rate(p$r_met_int * p$hr_und_int)))
  set_row("HIGH_UND", c(HIGH_TX_1 = d_cs, MET = p_from_rate(p$r_met_high * p$hr_und_high)))
  for (g in c("LOW", "INT")) {
    mv <- setNames(c(p$p_as_to_tx, m_as[[g]]), c(paste0(g, "_TX_1"), "MET"))
    for (k in seq_len(da)) {
      nxt <- if (k < da) paste0(g, "_AS_", k + 1) else paste0(g, "_AS_L")
      set_row(paste0(g, "_AS_", k), mv, stay = nxt)
    }
    set_row(paste0(g, "_AS_L"), mv)
  }
  for (g in c("LOW", "INT", "HIGH")) {
    mv <- c(MET = m[[g]])
    for (k in seq_len(dp + 1)) {
      nxt <- if (k <= dp) paste0(g, "_TX_", k + 1) else paste0(g, "_TX_L")
      set_row(paste0(g, "_TX_", k), mv, stay = nxt)
    }
    set_row(paste0(g, "_TX_L"), mv)
  }
  set_row("MET", c(DEAD_PCA = p_from_rate(p$r_death_met)))
  for (d in c("DEAD_PCA", "DEAD_OC")) { T0[d, d] <- 1; Te0[d, d] <- 1 }
  list(T0 = T0, Te0 = Te0)
}

# ---- section 7: add other-cause mortality q to all alive rows ----
with_mortality <- function(M, q, alive) {
  M[alive, ] <- (1 - q) * M[alive, , drop = FALSE]
  M[alive, "DEAD_OC"] <- M[alive, "DEAD_OC"] + q
  M
}

# ---- section 8: annual cost and decrement per state ----
state_rewards <- function(p, S) {
  da <- n_as(p); dp <- n_post(p)
  tx <- tx_quantities(p)
  cst <- setNames(numeric(length(S)), S)
  dec <- cst
  for (g in c("LOW", "INT")) {
    for (k in seq_len(da)) {
      s <- paste0(g, "_AS_", k)
      cst[s] <- if (k == 1) p$c_as_year1 else p$c_as_year
      dec[s] <- p$du_as
    }
    cst[paste0(g, "_AS_L")] <- p$c_as_late
    dec[paste0(g, "_AS_L")] <- if (p$late_keep) p$du_as else 0
  }
  for (g in c("LOW", "INT", "HIGH")) {
    dec[paste0(g, "_TX_1")] <- if (g == "HIGH") tx$high_du1 else tx$lowint_du1
    if (dp >= 1) for (k in 2:(dp + 1)) {
      s <- paste0(g, "_TX_", k)
      cst[s] <- p$c_fu_year
      dec[s] <- p$du_tx_longterm
    }
    cst[paste0(g, "_TX_L")] <- p$c_as_late
    dec[paste0(g, "_TX_L")] <- if (p$late_keep) p$du_tx_longterm else 0
  }
  cst["MET"] <- p$c_met_year
  list(cost = cst, dec = dec)
}

# ---- sections 7-10: cohort simulation for one strategy ----
run_strategy <- function(p, strategy, return_trace = FALSE) {
  dt <- decision_tree(p, strategy)
  S <- names(dt$v)
  G <- state_groups(S)
  n <- length(S)
  alive <- G$ALIVE
  tx <- tx_quantities(p)
  rw <- state_rewards(p, S)

  mats <- disease_matrices(p, p$p_det_und_low, p$p_det_und_cs)
  mats_late <- if (p$det_switch_year > 0)
    disease_matrices(p, p$p_det_und_low_late, p$p_det_und_cs_late) else mats

  rebx_cost <- p$c_biopsy_sys + p$p_infect_hosp * p$c_infect_hosp + p$p_retention * p$c_retention +
    p$p_ed_visit * p$c_ed_visit
  rebx_dq <- p$du_biopsy + p$p_infect_hosp * p$du_infect + p$p_retention * p$du_retention

  low_src <- c("LOW_UND", grep("^LOW_AS_", S, value = TRUE))
  int_src <- c("INT_UND", grep("^INT_AS_", S, value = TRUE))

  n_cycles <- p$max_age - p$start_age
  trace <- matrix(0, n_cycles + 1, n, dimnames = list(NULL, S))
  trace[1, ] <- dt$v

  m0 <- if (p$mult_decrements) u_age(p, p$start_age) else 1
  cost <- dt$cost
  qaly <- -dt$dq * m0
  ly <- 0
  cc <- c(c_as = 0, c_fu = 0, c_met = 0, c_tx_later = 0, c_eol = 0, c_psafu = 0)
  cum <- c(met = 0, pca_death = 0, tx_later = 0, late_diag = 0)

  v <- dt$v
  for (t in seq_len(n_cycles)) {
    age <- p$start_age + t - 1
    q <- p$life_table[min(age, 100) + 1]
    mm <- if (p$det_switch_year > 0 && t > p$det_switch_year) mats_late else mats
    Tm <- with_mortality(mm$T0, q, alive)
    Te <- with_mortality(mm$Te0, q, alive)

    flow <- v * Tm                      # flow[i, j] = v[i] * T[i, j]
    v_new <- colSums(flow)
    vm <- 0.5 * (v + as.vector(v %*% Te))

    # section 9: events
    new_met <- sum(flow[, "MET"]) - flow["MET", "MET"]
    new_pcad <- flow["MET", "DEAD_PCA"]
    to_lowint_tx <- sum(flow[low_src, "LOW_TX_1"]) + sum(flow[int_src, "INT_TX_1"])
    to_high_tx <- flow["HIGH_UND", "HIGH_TX_1"] + flow["INT_UND", "HIGH_TX_1"]
    new_diag <- sum(flow["LOW_UND", c("LOW_AS_1", "LOW_TX_1")]) +
      sum(flow["INT_UND", c("INT_AS_1", "INT_TX_1", "HIGH_TX_1")]) +
      flow["HIGH_UND", "HIGH_TX_1"]
    late_bx <- new_diag * p$bx_per_late_diag
    tx_c <- to_lowint_tx * tx$lowint_c + to_high_tx * tx$high_c
    ev_c <- tx_c + new_pcad * p$c_eol_pca + late_bx * rebx_cost
    ev_dq <- new_diag * p$du_diag + late_bx * rebx_dq
    if (t <= p$n_psa_fu_years) {
      fu_c <- sum(v[G$UNDIAG]) * p$c_psa_fu_year
      rebx <- dt$info$avoided_bx * p$p_rebx_neg / p$n_psa_fu_years
      fu_c <- fu_c + rebx * rebx_cost
      ev_dq <- ev_dq + rebx * rebx_dq
    } else fu_c <- 0

    # section 8: utilities
    ub <- u_age(p, age + 0.5)
    u <- numeric(n)
    if (p$mult_decrements) {
      u[alive] <- ub * (1 - rw$dec[alive])
      ev_dq <- ev_dq * ub
    } else {
      u[alive] <- ub - rw$dec[alive]
    }
    u[S == "MET"] <- p$u_met

    # section 10: accumulation
    dc <- (1 + p$disc_c)^-(t - 0.5)
    de <- (1 + p$disc_e)^-(t - 0.5)
    cost <- cost + dc * (sum(vm * rw$cost) + ev_c + fu_c)
    qaly <- qaly + de * (sum(vm * u) - ev_dq)
    ly <- ly + de * sum(vm[alive])
    cc["c_as"] <- cc["c_as"] + dc * sum(vm[G$AS] * rw$cost[G$AS])
    cc["c_fu"] <- cc["c_fu"] + dc * sum(vm[G$TX] * rw$cost[G$TX])
    cc["c_met"] <- cc["c_met"] + dc * vm[S == "MET"] * p$c_met_year
    cc["c_tx_later"] <- cc["c_tx_later"] + dc * tx_c
    cc["c_eol"] <- cc["c_eol"] + dc * new_pcad * p$c_eol_pca
    cc["c_psafu"] <- cc["c_psafu"] + dc * (fu_c + late_bx * rebx_cost)
    cum <- cum + c(new_met, new_pcad, to_lowint_tx + to_high_tx, new_diag)

    v <- v_new
    trace[t + 1, ] <- v
  }

  out <- c(list(cost = cost, qaly = qaly, ly = ly, diag_cost = dt$cost, diag_dq = dt$dq),
           as.list(cum), as.list(cc), dt$info)
  if (return_trace) out$trace <- trace
  out
}

compare_strategies <- function(p) {
  a <- run_strategy(p, "SOC")
  b <- run_strategy(p, "PET")
  d_cost <- b$cost - a$cost
  d_qaly <- b$qaly - a$qaly
  list(soc = a, pet = b, d_cost = d_cost, d_qaly = d_qaly,
       icer = if (abs(d_qaly) > 1e-12) d_cost / d_qaly else Inf,
       nmb100 = d_qaly * 1e5 - d_cost, nmb150 = d_qaly * 1.5e5 - d_cost)
}

# section 11.9 output set
fmt_result <- function(r) {
  list(soc_cost = r$soc$cost, pet_cost = r$pet$cost, soc_qaly = r$soc$qaly, pet_qaly = r$pet$qaly,
       soc_ly = r$soc$ly, pet_ly = r$pet$ly, d_cost = r$d_cost, d_qaly = r$d_qaly, icer = r$icer,
       nmb100 = r$nmb100, nmb150 = r$nmb150,
       soc_met = r$soc$met, pet_met = r$pet$met, soc_pcad = r$soc$pca_death, pet_pcad = r$pet$pca_death,
       soc_bx = r$soc$n_bx, pet_bx = r$pet$n_bx,
       soc_det_cs = r$soc$det_cs, pet_det_cs = r$pet$det_cs,
       soc_det_ins = r$soc$det_ins, pet_det_ins = r$pet$det_ins,
       pet_und_cs = r$pet$und_cs, soc_und_cs = r$soc$und_cs,
       soc_diag_cost = r$soc$diag_cost, pet_diag_cost = r$pet$diag_cost,
       soc_treated_now = r$soc$treated_now, pet_treated_now = r$pet$treated_now,
       soc_tx_later = r$soc$tx_later, pet_tx_later = r$pet$tx_later)
}
