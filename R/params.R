# PRIMARY2 cost-effectiveness model
# Base-case parameters (model_specification.md, section 3)

rate_from_cum <- function(P, y) -log(1 - P) / y
p_from_rate <- function(r) 1 - exp(-r)

# ---- section 3.7: PSMA PET/CT payment ----
PET_FACILITY <- 1460.92    # CPT 78815, APC 5594 (CMS OPPS Addendum B, October 2026)
PET_PROF <- 109.56         # CPT 78815-26 (CY2026 physician fee schedule)
# Radiopharmaceutical: OPPS payment per mCi (Addendum B, October 2026) x administered activity in mCi.
# HCPCS: Illuccix A9596, Locametz A9800, Pylarify A9595, Posluma A9608, UCSF A9593, UCLA A9594;
# with transitional pass-through status: Gozellix A9616, Pylarify TruVu A9613
TRACER <- c(illuccix = 478.52 * 5, locametz = 362.50 * 5, pylarify = 346.49 * 9,
            posluma = 292.70 * 8, ucsf = 550.13 * 5, ucla = 363.50 * 5,
            gozellix = 1171.30 * 5, pylarify_truvu = 652.515 * 9)
PET_TRACER_BASE <- 0.5 * (0.5 * (TRACER[["illuccix"]] + TRACER[["locametz"]]) + TRACER[["pylarify"]])
C_PET <- PET_FACILITY + PET_PROF + PET_TRACER_BASE
C_PET_BY_AGENT <- PET_FACILITY + PET_PROF + TRACER
C_PET_LO <- min(C_PET_BY_AGENT)
C_PET_HI <- max(C_PET_BY_AGENT)

# ---- section 3.8: biopsy episode costs (CY2026 national payments) ----
# Facility: OPPS APC 5374 and ASC payment rate. Professional: physician fee schedule, conversion factor 33.4009.
#   55710 systematic + MRI fusion: 652.32 office / 188.38 facility; 55712 targeted only: 606.89 / 157.99;
#   55715 each additional target: 81.16 / 47.10
# Pathology: Medicare pays one unit of HCPCS G0416 per patient for all prostate needle biopsy specimens, not CPT 88305
#   per specimen (CMS NCCI Policy Manual 2026, chapter 10, section L.10). Hospital outpatient: professional component
#   only, the technical component is packaged.
PATH_G0416 <- c(global = 356.72, prof = 167.34)
PATH_88305 <- c(global = 70.14, prof = 35.07)      # per specimen, scenario only
N_SPEC_SYS <- 14
N_SPEC_TGT <- 11                                   # 14 x 19.6 / 24.8 cores in PRIMARY2
SHARE_TGT_PLUS_SYS <- (28 + 7 + 7) / 165           # PSMA-arm biopsies with systematic cores
SITE_MIX <- c(office = 0.5, asc = 0.25, hopd = 0.25)

# Episode costs by site for given pathology payments (global, professional) per episode
biopsy_costs <- function(path_sys, path_tgt) {
  sys <- c(office = 652.32 + 81.16 + path_sys[["global"]],
           asc    = 1723 + 188.38 + 47.10 + path_sys[["global"]],
           hopd   = 3601 + 188.38 + 47.10 + path_sys[["prof"]])
  tgt_only <- c(office = 606.89 + path_tgt[["global"]],
                asc    = 1723 + 157.99 + path_tgt[["global"]],
                hopd   = 3601 + 157.99 + path_tgt[["prof"]])
  tgt <- (1 - SHARE_TGT_PLUS_SYS) * tgt_only + SHARE_TGT_PLUS_SYS * sys
  list(sys = sys, tgt = tgt, mean_sys = sum(SITE_MIX * sys[names(SITE_MIX)]),
       mean_tgt = sum(SITE_MIX * tgt[names(SITE_MIX)]))
}
BX <- biopsy_costs(PATH_G0416, PATH_G0416)
BX_SYS <- BX$sys
BX_TGT <- BX$tgt
C_BX_SYS <- BX$mean_sys
C_BX_TGT <- BX$mean_tgt
BX_PER_SPECIMEN <- biopsy_costs(N_SPEC_SYS * PATH_88305, N_SPEC_TGT * PATH_88305)

# ---- section 3.6: literature costs in US$ 2026 (CPI medical care, semiannual averages, BLS CUUS0000SAM) ----
CPI_MEDICAL <- list("2017" = c(473.710, 476.934), "2018" = c(483.808, 485.606), "2019" = c(492.927, 503.900),
                    "2020" = c(516.443, 521.308), "2023" = c(548.464, 549.705), "2025" = c(576.029, 584.989))
CPI_2026_H1 <- 592.116
cpi_factor <- function(year) CPI_2026_H1 / mean(CPI_MEDICAL[[as.character(year)]])
to_2026 <- function(x, year) 10 * round(x * cpi_factor(year) / 10)

# Karsh 2026, US$ 2023 per patient per year; mean follow-up = person-years / patients
TX_COSTS <- c("c_rp", "c_rt", "c_rp_high", "c_rt_adt")
KARSH_ALL <- setNames(c(16991, 24604, 23820, 34441), TX_COSTS)      # all-cause
KARSH_PCA <- setNames(c(7264, 12385, 13354, 20211), TX_COSTS)       # prostate cancer-related
KARSH_FU  <- setNames(c(16562 / 4120, 39724 / 10321, 19793 / 5359, 23345 / 6745), TX_COSTS)
C_TX_ALL <- to_2026(KARSH_ALL, 2023)
C_TX_PCA_YEAR <- to_2026(KARSH_PCA, 2023)
C_TX_PCA_CUM <- to_2026(KARSH_PCA * KARSH_FU, 2023)
C_MET_LO <- to_2026(45391, 2019)          # Olsen 2023
C_MET_HI <- to_2026(88492 + 4049, 2023)   # ADT + ARSI, Kunst 2025

# ---- section 3.9: life table ----
load_life_table <- function(path) {
  lt <- utils::read.csv(path)
  stopifnot(nrow(lt) == 101, all(lt$age == 0:100))
  lt$qx
}

# ---- sections 3.1-3.6: base case ----
base_params <- function(life_table) {
  list(
    start_age = 61, max_age = 100, disc_c = 0.03, disc_e = 0.03,
    life_table = life_table,
    # 3.1 PRIMARY2 diagnostic outcomes, completed-pathway population (Buteau, Lancet Oncol 2026)
    soc_p_cs = 51 / 294, soc_p_ins = 105 / 294,
    pet_p_biopsy = 165 / 324, pet_p_cs = 39 / 324, pet_p_ins = 46 / 324,
    soc_share_high = 16 / 51, pet_share_high = 14 / 39,
    # prevalence: negative = equal to detection by systematic biopsy
    prev_cs = -1, prev_ins = -1, soc_p_biopsy = 1, pet_p_scan = 1,
    # 3.2 biopsy complications: ProBE-PC (Mian 2024) 1/367 + NORAPP (Jacewicz 2022) 0/553; ED visits ProBE-PC
    p_infect_hosp = 1 / 920, p_retention = 23 / 2055,   # pooled: ProBE-PC 1/367, Jacewicz 2024 2/401, Stefanova 2019 20/1287
    p_ed_visit = 4 / 367,
    # 3.3 management: Cooperberg 2023, Diven 2024, Al Hussein Al Awamlh 2023, Antar 2026; ProtecT (Hamdy 2023)
    low_p_as = 0.60, int_p_as = 0.20, p_rp_given_tx = 0.59, high_p_rp = 0.64,
    p_as_to_tx = 0.07, p_upgrade_late = 0.20,
    # 3.4 natural history: ProtecT (Hamdy 2023), PIVOT (Wilt 2017, HR 0.63); detection rates: assumptions
    r_met_low = rate_from_cum(0.05, 15), r_met_int = rate_from_cum(0.09, 15),
    r_met_high = rate_from_cum(0.20, 15),
    hr_as_int = 1.5, hr_und_low = 1.0, hr_und_int = 1 / 0.63, hr_und_high = 1 / 0.63,
    p_det_und_low = 0.05, p_det_und_cs = 0.25,
    det_switch_year = 0, p_det_und_cs_late = 0.065, p_det_und_low_late = 0.02,
    r_death_met = rate_from_cum(0.5, 4),
    # 3.5 utilities: Heijnsdijk 2012 (ERSPC), Stewart 2005; baseline Jiang 2021
    u_base = 0.82, u_age_decline_per_year = 0.003,
    du_as = 0.03, dur_as = 7,
    du_tx_year1_rp = 0.25, du_tx_year1_rt = 0.23, du_adt = 0.10,
    du_tx_longterm = 0.05, dur_post = 9, late_keep = FALSE,
    u_met = 0.68, mult_decrements = FALSE,
    du_biopsy = 0.006, du_diag = 0.0167, du_infect = 0.023, du_retention = 0.008,
    du_pet_wait = 0,
    # 3.6 costs: Gross 2019 (infection), Magnani 2021 (surveillance), Karsh 2026 (treatment), Yun 2023 (follow-up);
    #     metastatic disease and end-of-life cost: assumptions
    c_pet = C_PET, c_biopsy_sys = C_BX_SYS, c_biopsy_tgt = C_BX_TGT,
    c_infect_hosp = to_2026(8959, 2018), c_retention = 700, c_ed_visit = 545,
    c_as_year1 = to_2026(2.97 * 365, 2017), c_as_year = to_2026(2.71 * 365, 2017), c_as_late = 300,
    c_rp = C_TX_ALL[["c_rp"]], c_rt = C_TX_ALL[["c_rt"]],
    c_rp_high = C_TX_ALL[["c_rp_high"]], c_rt_adt = C_TX_ALL[["c_rt_adt"]],
    c_fu_year = to_2026(1353, 2020),   # Yun 2023, Table 2 (US$ 2020)
    c_met_year = to_2026(70000, 2025), c_eol_pca = to_2026(10000, 2025),
    c_psa_fu_year = 450, n_psa_fu_years = 3,
    p_rebx_neg = 0, bx_per_late_diag = 1
  )
}

# Replace named parameters; refuses unknown names (catches typos in scenarios)
modify <- function(p, ...) {
  ch <- list(...)
  unknown <- setdiff(names(ch), names(p))
  if (length(unknown)) stop("unknown parameter(s): ", paste(unknown, collapse = ", "))
  p[names(ch)] <- ch
  p
}
