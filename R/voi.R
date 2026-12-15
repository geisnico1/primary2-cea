# PRIMARY2 cost-effectiveness model
# Value of information (model_specification.md, section 13)

EVPPI_GROUPS <- list(
  "PRIMARY2 diagnostic outcomes" = c("soc_p_cs", "soc_p_ins", "pet_p_cs", "pet_p_ins", "pet_p_biopsy",
                                     "soc_share_high", "pet_share_high"),
  "Missed and undetected cancer (HRs, detection, upgrading)" = c("hr_und_low", "p_det_und_low", "hr_und_int",
                                                                 "p_det_und_cs", "p_upgrade_late"),
  "Metastasis and survival rates" = c("r_met_low", "r_met_int", "r_met_high", "r_death_met", "hr_as_int"),
  "Treatment allocation" = c("low_p_as", "int_p_as", "p_rp_given_tx", "high_p_rp", "p_as_to_tx"),
  "Utilities and decrement durations" = c("du_as", "dur_as", "du_tx_year1_rp", "du_tx_year1_rt", "du_adt",
                                          "du_tx_longterm", "dur_post", "du_biopsy", "du_diag", "u_base", "u_met"),
  "Costs" = c("c_pet", "c_biopsy_sys", "c_biopsy_tgt", "c_as_year1", "c_as_year", "c_as_late", "c_rp", "c_rt",
              "c_rp_high", "c_rt_adt", "c_fu_year", "c_met_year", "c_eol_pca", "c_psa_fu_year"),
  "Biopsy complications" = c("p_infect_hosp", "p_retention", "p_ed_visit", "du_infect", "du_retention",
                             "c_infect_hosp", "c_retention", "c_ed_visit")
)

evpi <- function(inb) mean(pmax(inb, 0)) - max(mean(inb), 0)

# Strong, Oakley & Brennan (2014): regress INB on the parameter group with a GAM; tensor-product smooth of the
# first two parameters (6 x 6 basis functions) plus a univariate smooth (8 basis functions) for each further
# parameter; smoothing parameters by REML (mgcv). Python uses pygam with fixed penalties, so results differ
# slightly (spec 13).
evppi <- function(inb, X, cols) {
  d <- data.frame(inb = inb, X[, cols, drop = FALSE])
  terms <- sprintf("te(%s, %s, k = c(6, 6))", cols[1], cols[2])
  if (length(cols) > 2) terms <- c(terms, sprintf("s(%s, k = 8)", cols[-(1:2)]))
  fit <- mgcv::gam(stats::as.formula(paste("inb ~", paste(terms, collapse = " + "))), data = d, method = "REML")
  g <- stats::fitted(fit)
  mean(pmax(g, 0)) - max(mean(g), 0)
}

voi_table <- function(psa, X, wtps = c(50000, 100000, 150000)) {
  rows <- lapply(wtps, function(w) {
    inb <- psa$d_qaly * w - psa$d_cost
    row <- data.frame(wtp = w, evpi = evpi(inb))
    for (g in names(EVPPI_GROUPS)) row[[g]] <- evppi(inb, X, EVPPI_GROUPS[[g]])
    row
  })
  out <- do.call(rbind, rows)
  names(out) <- c("wtp", "evpi", names(EVPPI_GROUPS))
  out
}
