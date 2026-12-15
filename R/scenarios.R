# PRIMARY2 cost-effectiveness model
# Scenarios (model_specification.md, section 11.3) and one-way ranges (section 11.4)

fmt_usd0 <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)

# Each scenario is a function of the base parameter list p (references to p are base values).
SCENARIOS <- list(
  "Base case" = function(p) p,
  "Intention-to-treat population" = function(p) modify(
    p, prev_cs = 51 / 294, prev_ins = 105 / 294, soc_p_biopsy = 294 / 329, soc_p_cs = 51 / 329,
    soc_p_ins = 105 / 329, pet_p_scan = 329 / 331, pet_p_biopsy = 165 / 331, pet_p_cs = 39 / 331,
    pet_p_ins = 46 / 331),
  "Prespecified per-protocol population (csPCa 18.4 % vs 11.4 %)" = function(p) modify(
    p, soc_p_cs = 47 / 255, pet_p_cs = 27 / 236),
  "Equal csPCa detection (no missed cancers)" = function(p) modify(
    p, pet_p_cs = p$soc_p_cs, pet_share_high = p$soc_share_high),
  "Missed csPCa diagnosed slowly (6.5 %/y, symptomatic)" = function(p) modify(p, p_det_und_cs = 0.065),
  "Missed csPCa diagnosed quickly (50 %/y)" = function(p) modify(p, p_det_und_cs = 0.50),
  "No excess hazard for missed csPCa (HR 1.0)" = function(p) modify(p, hr_und_int = 1.0, hr_und_high = 1.0),
  "PIVOT risk-group HRs for missed csPCa (ISUP 2: 1.89; ISUP ≥3: 1.56)" = function(p) modify(
    p, hr_und_int = 1 / 0.53, hr_und_high = 1 / 0.64),
  "HRs as in Privé et al. (1.85 / 2.38 / 2.70)" = function(p) modify(
    p, hr_und_low = 1.85, hr_und_int = 2.38, hr_und_high = 2.70),
  "Undetected ISUP 1 carries PIVOT low-risk HR (1.35)" = function(p) modify(p, hr_und_low = 1 / 0.74),
  "Undetected ISUP 1 carries pooled PIVOT HR (1.59)" = function(p) modify(p, hr_und_low = 1 / 0.63),
  "Two biopsies per later diagnosis (one negative)" = function(p) modify(p, bx_per_late_diag = 2),
  "Undetected ISUP 1 diagnosed 20 %/y" = function(p) modify(p, p_det_und_low = 0.20),
  "No utility decrement for AS" = function(p) modify(p, du_as = 0),
  "Keeney et al. EQ-5D decrements (AS 0.10; post-recovery 0.14; year 1 RP 0.12, RT 0.17)" = function(p) modify(
    p, du_as = 0.10, du_tx_longterm = 0.14, du_tx_year1_rp = 0.12, du_tx_year1_rt = 0.17),
  "Lifelong AS and post-recovery decrements" = function(p) modify(p, late_keep = TRUE),
  "No utility loss from biopsy, diagnosis, surveillance or treatment" = function(p) modify(
    p, du_as = 0, du_tx_longterm = 0, du_tx_year1_rp = 0, du_tx_year1_rt = 0, du_adt = 0,
    du_biopsy = 0, du_diag = 0, du_infect = 0, du_retention = 0),
  "No upgrading of late-diagnosed missed csPCa" = function(p) modify(p, p_upgrade_late = 0),
  "50 % upgrading of late-diagnosed missed csPCa" = function(p) modify(p, p_upgrade_late = 0.5),
  "Negative repeat biopsy in 25 % of PET-negative men within 3 years" = function(p) modify(p, p_rebx_neg = 0.25),
  "Negative repeat biopsy in 50 % of PET-negative men within 3 years" = function(p) modify(p, p_rebx_neg = 0.50),
  "All PSMA-arm biopsies with systematic cores (biopsy cost equal)" = function(p) modify(
    p, c_biopsy_tgt = p$c_biopsy_sys),
  "All ISUP 1 managed with AS (no overtreatment)" = function(p) modify(p, low_p_as = 1),
  "PSMA PET/CT at Dutch price (€1,129 ≈ US$1,250)" = function(p) modify(p, c_pet = 1250),
  "PSMA PET/CT with lowest-paid agent, gozetotide (US$LO)" = function(p) modify(p, c_pet = C_PET_LO),
  "PSMA PET/CT with highest-paid agent, pass-through piflufolastat (US$HI)" = function(p) modify(p, c_pet = C_PET_HI),
  "Office-based biopsies only" = function(p) modify(
    p, c_biopsy_sys = BX_SYS[["office"]], c_biopsy_tgt = BX_TGT[["office"]]),
  "Hospital-outpatient biopsies only" = function(p) modify(
    p, c_biopsy_sys = BX_SYS[["hopd"]], c_biopsy_tgt = BX_TGT[["hopd"]]),
  "Pathology paid per specimen (CPT 88305; 14 vs 11 specimens)" = function(p) modify(
    p, c_biopsy_sys = BX_PER_SPECIMEN$mean_sys, c_biopsy_tgt = BX_PER_SPECIMEN$mean_tgt),
  "PI-RADS 3 subgroup (csPCa 19.5 % vs 13.6 %, exploratory)" = function(p) modify(
    p, soc_p_cs = 29 / 149, pet_p_cs = 24 / 176),
  "PI-RADS 2 subgroup (csPCa 12.2 % vs 9.7 %, exploratory)" = function(p) modify(
    p, soc_p_cs = 22 / 180, pet_p_cs = 15 / 155),
  "2-year horizon (trial follow-up)" = function(p) modify(p, max_age = p$start_age + 2),
  "10-year horizon" = function(p) modify(p, max_age = p$start_age + 10),
  "No discounting" = function(p) modify(p, disc_c = 0, disc_e = 0),
  "5 % discounting" = function(p) modify(p, disc_c = 0.05, disc_e = 0.05),
  "Start age 70" = function(p) modify(p, start_age = 70),
  "Metastatic cost US$METLO/y (Olsen 2023)" = function(p) modify(p, c_met_year = C_MET_LO),
  "Metastatic cost US$METHI/y (ADT + ARSI)" = function(p) modify(p, c_met_year = C_MET_HI),
  "Prostate cancer-related treatment costs, per year (Karsh 2026)" = function(p) do.call(
    modify, c(list(p), as.list(C_TX_PCA_YEAR))),
  "Prostate cancer-related treatment costs, cumulative over follow-up (Karsh 2026)" = function(p) do.call(
    modify, c(list(p), as.list(C_TX_PCA_CUM))),
  # 1,776 in the supplement equals the annual cost of biochemical recurrence in US$ 2009 (Cooperberg 2013)
  "Follow-up cost after treatment US$2,030/y (Yun 2023 supplement)" = function(p) modify(
    p, c_fu_year = to_2026(1776, 2020)),
  "Low-overtreatment management (ISUP 1: 95 % AS; ISUP 2: 40 % AS)" = function(p) modify(
    p, low_p_as = 0.95, int_p_as = 0.40),
  "Multiplicative utility decrements (applied to age-specific norms)" = function(p) modify(p, mult_decrements = TRUE),
  "PSA-driven detection only during 3-year follow-up (thereafter csPCa 6.5 %/y, ISUP 1 2 %/y)" = function(p) modify(
    p, det_switch_year = 3),
  "Pessimistic composite for PSMA pathway" = function(p) modify(
    p, hr_und_low = 1.85, hr_und_int = 3.0, hr_und_high = 3.0, p_det_und_low = 0.20, du_as = 0,
    du_tx_longterm = 0.02, p_det_und_cs = 0.065, p_upgrade_late = 0.5, c_pet = C_PET_HI,
    c_biopsy_sys = BX_SYS[["office"]], c_biopsy_tgt = BX_TGT[["office"]], bx_per_late_diag = 2),
  "Optimistic composite for PSMA pathway" = function(p) modify(
    p, hr_und_int = 1.0, hr_und_high = 1.0, p_det_und_low = 0.02, late_keep = TRUE, c_pet = C_PET_LO,
    c_biopsy_sys = BX_SYS[["hopd"]], c_biopsy_tgt = BX_TGT[["hopd"]])
)
for (k in c("C_PET_LO US$LO", "C_PET_HI US$HI", "C_MET_LO US$METLO", "C_MET_HI US$METHI")) {
  k <- strsplit(k, " ")[[1]]
  names(SCENARIOS) <- sub(k[2], paste0("US$", fmt_usd0(get(k[1]))), names(SCENARIOS), fixed = TRUE)
}

# One-way ranges (low, high). "hr_und_cs" and "discount" are joint parameters.
DSA_RANGES <- list(
  c_pet = c(C_PET_LO, C_PET_HI),
  c_biopsy_sys = c(BX_SYS[["office"]], BX_SYS[["hopd"]]),
  c_biopsy_tgt = c(BX_TGT[["office"]], BX_TGT[["hopd"]]),
  pet_p_cs = c(0.0893, 0.1603),   # Wilson 95% CI, as for the other PRIMARY2 proportions
  soc_p_cs = c(0.1341, 0.2212),
  pet_p_ins = c(0.1077, 0.1842),
  soc_p_ins = c(0.3047, 0.4132),
  pet_p_biopsy = c(0.4550, 0.5633),
  p_det_und_cs = c(0.065, 0.50),
  hr_und_cs = c(1.0, 3.0),
  r_met_int = c(rate_from_cum(0.05, 15), rate_from_cum(0.15, 15)),
  r_met_high = c(rate_from_cum(0.10, 15), rate_from_cum(0.30, 15)),
  r_met_low = c(rate_from_cum(0.02, 15), rate_from_cum(0.08, 15)),
  hr_und_low = c(1.0, 2.0),
  p_det_und_low = c(0.02, 0.20),
  du_as = c(0, 0.10),
  dur_as = c(4, 10),
  du_tx_longterm = c(0.02, 0.14),
  dur_post = c(4, 14),
  du_tx_year1_rp = c(0.12, 0.33),
  du_diag = c(0, 0.033),
  du_biopsy = c(0.003, 0.012),
  u_met = c(0.55, 0.80),
  low_p_as = c(0.40, 0.80),
  int_p_as = c(0.05, 0.40),
  c_met_year = c(C_MET_LO, C_MET_HI),
  c_as_year = to_2026(c(800, 1500), 2025),
  c_rp = to_2026(c(0.7, 1.3) * KARSH_ALL[["c_rp"]], 2023),
  c_rt = to_2026(c(0.7, 1.3) * KARSH_ALL[["c_rt"]], 2023),
  c_fu_year = to_2026(c(700, 3000), 2025),
  p_infect_hosp = c(0, 0.014),
  c_infect_hosp = to_2026(c(8672, 19121), 2018),
  r_death_met = c(rate_from_cum(0.5, 6), rate_from_cum(0.5, 3)),
  discount = c(0, 0.05),
  p_upgrade_late = c(0, 0.50),
  p_rebx_neg = c(0, 0.5),
  p_as_to_tx = c(0.04, 0.10),
  p_retention = c(0.003, 0.016),
  bx_per_late_diag = c(1, 2)
)

set_dsa_param <- function(p, name, value) {
  switch(name,
         hr_und_cs = modify(p, hr_und_int = value, hr_und_high = value),
         discount = modify(p, disc_c = value, disc_e = value),
         { ch <- list(value); names(ch) <- name; do.call(modify, c(list(p), ch)) })
}
