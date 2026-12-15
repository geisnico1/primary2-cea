# PRIMARY2 cost-effectiveness model – implementation specification

Version: describes model **v7.1** (14 Dec 2026). Section 17 lists the changes from v6, section 18 those from v7.
Purpose: a language-independent description of the model. The model is implemented twice, in R and in Python
(double programming); the Python results are the reference for the tests (`tests/reference_python/`; the Python
code is not part of the public repository).

## 0. How to use this document

- The re-implementation is written **from this document**, not by translating the Python code. Where this
  document is unclear, the question is recorded (section 16) and settled by the authors; only then is the
  Python code consulted.
- Everything needed for the base case, all deterministic analyses and the probabilistic analysis is specified
  here. The figures are drawn from the result files and are not specified.
- Comparison targets: deterministic results must agree with the Python results to a relative difference of ≤1e-9.
  Probabilistic results are compared (a) exactly, by running the R model on the Python draws (`psa_draws.csv`), and
  (b) statistically, with R's own draws. EVPPI is compared approximately (different GAM software).
- Section 16 lists observations on the model for discussion with the authors; they are not changes.

## 1. Decision problem

| Item | Specification |
|---|---|
| Population | Biopsy-naive men with PI-RADS 3 or clinically high-risk PI-RADS 2 MRI (PRIMARY2) |
| Strategies | **SOC**: systematic transperineal biopsy for all men. **PET**: [68Ga]Ga-PSMA-11 PET/CT for all; PRIMARY score 3–5 → PSMA/MRI-targeted transperineal biopsy; 1–2 → PSA follow-up without biopsy |
| Perspective | US healthcare sector, Medicare national payment rates |
| Start age / horizon | 61 years; until age 100 (`max_age`), i.e. `n_cycles = max_age − start_age` = 39 annual cycles |
| Discounting | 3% per year for costs and QALYs; discount factor for cycle t: (1 + r)^−(t − 0.5) |
| Outcomes | Discounted costs, QALYs, life years; incremental cost, incremental QALYs, ICER, NMB |
| Structure | Decision tree at time 0, followed by a cohort Markov model with annual cycles |

## 2. Notation and helper functions

- `rate_from_cum(P, y) = −ln(1 − P) / y` – constant annual hazard from a cumulative risk P over y years.
- `p_from_rate(r) = 1 − exp(−r)` – annual probability from an annual hazard.
- `u_age(a) = max(0, u_base − u_age_decline_per_year × max(0, a − 65))` – age-specific utility norm.
- `da = max(1, round(dur_as))`, `dp = max(0, round(dur_post))` – integer tunnel lengths. `round` is round
  half to even (relevant only if a value is exactly x.5; does not occur with base values).
- Life table `q[a]`: annual probability of death from other causes for males, a = 0…100 (section 3.9);
  index used as `q[min(a, 100)]`.

## 3. Parameters (base case)

### 3.1 PRIMARY2 diagnostic outcomes (completed-pathway population; Buteau et al., Lancet Oncol 2026)

| Name | Value | Meaning |
|---|---|---|
| `soc_p_cs` | 51/294 | csPCa detected, SOC |
| `soc_p_ins` | 105/294 | Low-grade (clinically insignificant) cancer detected, SOC |
| `pet_p_biopsy` | 165/324 | Share biopsied, PET |
| `pet_p_cs` | 39/324 | csPCa detected, PET |
| `pet_p_ins` | 46/324 | Low-grade cancer detected, PET |
| `soc_share_high` | 16/51 | Share of detected csPCa that is ISUP ≥3, SOC |
| `pet_share_high` | 14/39 | Share of detected csPCa that is ISUP ≥3, PET |
| `prev_cs` | −1 | Prevalence of csPCa; a negative value means "= `soc_p_cs`" |
| `prev_ins` | −1 | Prevalence of low-grade cancer; negative means "= `soc_p_ins`" |
| `soc_p_biopsy` | 1 | Share of SOC men biopsied |
| `pet_p_scan` | 1 | Share of PET men scanned |

### 3.2 Biopsy complications (per biopsy episode)

| Name | Value | Meaning |
|---|---|---|
| `p_infect_hosp` | 1/920 | Infection with hospitalisation (ProBE-PC 1/367, NORAPP 0/553) |
| `p_retention` | 23/2055 | Urinary retention, pooled: ProBE-PC 1/367, Jacewicz 2024 2/401, Stefanova 2019 20/1287 |
| `p_ed_visit` | 4/367 | Emergency department visit (ProBE-PC: 3 for infection, 1 other) |

### 3.3 Management

| Name | Value | Meaning |
|---|---|---|
| `low_p_as` | 0.60 | Low-grade cancer managed with active surveillance (AS); rest treated radically |
| `int_p_as` | 0.20 | ISUP 2 managed with AS; rest treated radically |
| `p_rp_given_tx` | 0.59 | Prostatectomy among treated ISUP 1–2 (rest: radiotherapy) |
| `high_p_rp` | 0.64 | Prostatectomy among ISUP ≥3 (rest: radiotherapy + ADT); ISUP ≥3 is always treated |
| `p_as_to_tx` | 0.07 | Annual probability AS → radical treatment |
| `p_upgrade_late` | 0.20 | Share of later-diagnosed missed ISUP 2 that has progressed to ISUP ≥3 |

### 3.4 Natural history

| Name | Value | Meaning |
|---|---|---|
| `r_met_low` | rate_from_cum(0.05, 15) = 0.0034195529591700387 | Metastasis hazard, low-grade |
| `r_met_int` | rate_from_cum(0.09, 15) = 0.006287378631416086 | Metastasis hazard, ISUP 2 |
| `r_met_high` | rate_from_cum(0.20, 15) = 0.014876236754280648 | Metastasis hazard, ISUP ≥3 |
| `hr_as_int` | 1.5 | HR for metastasis, ISUP 2 on AS (vs treated) |
| `hr_und_low` | 1.0 | HR for metastasis, undetected low-grade cancer |
| `hr_und_int` | 1/0.63 | HR for metastasis, missed ISUP 2 (PIVOT) |
| `hr_und_high` | 1/0.63 | HR for metastasis, missed ISUP ≥3 (PIVOT) |
| `p_det_und_low` | 0.05 | Annual probability of diagnosing undetected low-grade cancer |
| `p_det_und_cs` | 0.25 | Annual probability of diagnosing missed csPCa |
| `det_switch_year` | 0 | If > 0: from cycle `det_switch_year + 1` onward, the two detection probabilities are replaced by the `_late` values |
| `p_det_und_cs_late` | 0.065 | Late detection, csPCa |
| `p_det_und_low_late` | 0.02 | Late detection, low-grade |
| `r_death_met` | rate_from_cum(0.5, 4) = 0.17328679513998632 | Prostate cancer death hazard in metastatic disease |

### 3.5 Utilities and decrements (Heijnsdijk et al. 2012 and others)

| Name | Value | Meaning |
|---|---|---|
| `u_base` | 0.82 | Utility norm up to age 65 |
| `u_age_decline_per_year` | 0.003 | Annual decline after age 65 |
| `du_as` | 0.03 | Annual decrement during AS (first `da` years of AS) |
| `dur_as` | 7 | Years with AS decrement |
| `du_tx_year1_rp` | 0.25 | First-year decrement, prostatectomy |
| `du_tx_year1_rt` | 0.23 | First-year decrement, radiotherapy |
| `du_adt` | 0.10 | Additional first-year decrement, RT + ADT (ISUP ≥3 only) |
| `du_tx_longterm` | 0.05 | Annual post-recovery decrement, treatment years 2 … dp+1 |
| `dur_post` | 9 | Years with post-recovery decrement |
| `late_keep` | FALSE | TRUE: AS and post-recovery decrements continue lifelong |
| `u_met` | 0.68 | Utility in metastatic disease (absolute value, see 8) |
| `mult_decrements` | FALSE | TRUE: decrements multiply the age norm; FALSE: subtracted |
| `du_biopsy` | 0.006 | One-off QALY loss per biopsy |
| `du_diag` | 0.0167 | One-off QALY loss per cancer diagnosis |
| `du_infect` | 0.023 | One-off QALY loss per infection with hospitalisation |
| `du_retention` | 0.008 | One-off QALY loss per urinary retention |
| `du_pet_wait` | 0 | One-off QALY loss per man in the PET strategy |

### 3.6 Costs (US$ 2026)

Medicare payments are CY2026 rates and are not adjusted. Literature values are inflated from the price year of the
source with the CPI for medical care (US city average, not seasonally adjusted, semiannual averages, BLS
CUUS0000SAM) and rounded to the nearest US$10: `to_2026(x, y) = 10 × round(x × 592.116 / CPI_y / 10)`, where 592.116
is the first half of 2026 and CPI_y the mean of the two semiannual values of year y:

| Year | First half | Second half | Factor to 2026 |
|---|---|---|---|
| 2017 | 473.710 | 476.934 | 1.2457 |
| 2018 | 483.808 | 485.606 | 1.2216 |
| 2019 | 492.927 | 503.900 | 1.1880 |
| 2020 | 516.443 | 521.308 | 1.1412 |
| 2023 | 548.464 | 549.705 | 1.0784 |
| 2025 | 576.029 | 584.989 | 1.0200 |


| Name | Value | Meaning |
|---|---|---|
| `c_pet` | 4180.96 (derived, 3.7) | PSMA PET/CT payment |
| `c_biopsy_sys` | 2124.855 (derived, 3.8) | Systematic biopsy episode |
| `c_biopsy_tgt` | 2048.788818181818 (derived, 3.8) | Biopsy episode, PSMA arm |
| `c_infect_hosp` | 10940 | Infection hospitalisation = to_2026(8959, 2018); Gross 2019, Table 1 (price year not stated, 2018 assumed) |
| `c_retention` | 700 | Urinary retention |
| `c_ed_visit` | 545 | Emergency department visit |
| `c_as_year1` | 1350 | AS, first year = to_2026(2.97 × 365, 2017); Magnani 2021 |
| `c_as_year` | 1230 | AS, years 2 … da = to_2026(2.71 × 365, 2017); Magnani 2021 |
| `c_as_late` | 300 | PSA-only follow-up after the AS phase and after the post-treatment phase (per year) |
| `c_rp` | 18320 | Prostatectomy episode (ISUP 1–2) = to_2026(16991, 2023); Karsh 2026 |
| `c_rt` | 26530 | Radiotherapy episode (ISUP 1–2) = to_2026(24604, 2023); Karsh 2026 |
| `c_rp_high` | 25690 | Prostatectomy episode (ISUP ≥3) = to_2026(23820, 2023); Karsh 2026 |
| `c_rt_adt` | 37140 | Radiotherapy + ADT episode (ISUP ≥3) = to_2026(34441, 2023); Karsh 2026 |
| `c_fu_year` | 1540 | Follow-up after treatment, years 2 … dp+1 (per year) = to_2026(1353, 2020); Yun 2023, Table 2 |
| `c_met_year` | 71400 | Metastatic disease (per year) = to_2026(70000, 2025); assumption between Olsen 2023 and Kunst 2025 |
| `c_eol_pca` | 10200 | One-off cost at prostate cancer death = to_2026(10000, 2025); assumption |
| `c_psa_fu_year` | 450 | PSA follow-up per year for men without a cancer diagnosis |
| `n_psa_fu_years` | 3 | Years of PSA follow-up |
| `p_rebx_neg` | 0 | Share of men without a PET-arm biopsy who have one negative repeat biopsy within the follow-up |
| `bx_per_late_diag` | 1 | Systematic biopsies per later diagnosis of a missed/undetected cancer |

Further source values used in ranges and scenarios: `C_MET_LO` = to_2026(45391, 2019) = 53,920 (Olsen 2023);
`C_MET_HI` = to_2026(88492 + 4049, 2023) = 99,790 (Kunst 2025); infection hospitalisation to_2026(8672, 2018) = 10,590
and to_2026(19121, 2018) = 23,360 (Gross 2019). Prostate cancer-related costs per patient per year of Karsh 2026
(US$ 2023; order c_rp, c_rt, c_rp_high, c_rt_adt): 7,264 / 12,385 / 13,354 / 20,211 → `C_TX_PCA_YEAR` = 7,830 / 13,360 /
14,400 / 21,790; multiplied before inflation by the mean follow-up in person-years per patient (16562/4120, 39724/10321,
19793/5359, 23345/6745) → `C_TX_PCA_CUM` = 31,490 / 51,400 / 53,190 / 75,430.

Derived treatment quantities (`tx`):
- `lowint_c = p_rp_given_tx × c_rp + (1 − p_rp_given_tx) × c_rt` (base 21,686.1)
- `high_c = high_p_rp × c_rp_high + (1 − high_p_rp) × c_rt_adt` (base 29,812)
- `lowint_du1 = p_rp_given_tx × du_tx_year1_rp + (1 − p_rp_given_tx) × du_tx_year1_rt` (base 0.2418)
- `high_du1 = high_p_rp × du_tx_year1_rp + (1 − high_p_rp) × (du_tx_year1_rt + du_adt)` (base 0.2788)

### 3.7 PSMA PET/CT payment (CMS OPPS Addendum B Oct 2026; physician fee schedule CY2026)

- Facility 1,460.92; professional component 109.56.
- Radiopharmaceutical per scan (payment per mCi × activity):
  Illuccix 478.52 × 5; Locametz 362.50 × 5; Pylarify 346.49 × 9; Posluma 292.70 × 8; UCSF 550.13 × 5;
  UCLA 363.50 × 5; Gozellix 1,171.30 × 5; Pylarify TruVu 652.515 × 9.
- Base tracer = 0.5 × (0.5 × (Illuccix + Locametz) + Pylarify) = 2,610.48.
- `c_pet` = facility + professional + tracer = 4,180.96.
- `C_PET_LO` / `C_PET_HI` = minimum / maximum of facility + professional + each tracer = 3,382.98 (Locametz) /
  7,443.115 (Pylarify TruVu).

### 3.8 Biopsy episode costs (CY2026 payments)

Pathology: Medicare pays one unit of HCPCS G0416 per patient for all prostate needle biopsy specimens, whatever their
number (CMS NCCI Policy Manual 2026, chapter 10, section L.10): 356.72 (global), 167.34 (professional component, hospital
outpatient; the technical component is packaged).

Per site of service:
- Systematic: office = 652.32 + 81.16 + 356.72; ASC = 1723 + 188.38 + 47.10 + 356.72;
  HOPD = 3601 + 188.38 + 47.10 + 167.34.
- Targeted only: office = 606.89 + 356.72; ASC = 1723 + 157.99 + 356.72; HOPD = 3601 + 157.99 + 167.34.
- PSMA-arm episode per site = (1 − s) × targeted-only + s × systematic, with s = (28 + 7 + 7)/165.
- Site mix: office 0.5, ASC 0.25, HOPD 0.25. `c_biopsy_sys` and `c_biopsy_tgt` are the mix-weighted means.
- Resulting values: systematic office 1,090.20 / ASC 2,315.20 / HOPD 4,003.82; PSMA arm office
  995.8329090… / ASC 2,257.4347272… / HOPD 3,946.0547272….
- Scenario 28 (pathology per specimen, as some commercial payers do): replace 356.72 / 167.34 by n × 70.14 / n × 35.07
  (CPT 88305) with n = 14 (systematic) or 11 (targeted): mix-weighted means 2,674.695 and 2,461.377590909091.

### 3.9 Life table

NCHS United States Life Tables 2023, males, q_x for ages 0–100 (q_100 = 1). The 101 values are given in
`lifetable_us_male_2023.py` of the Python model and are copied as data (not re-derived).

## 4. Decision tree (time 0)

Inputs per strategy:
- `prev_cs = soc_p_cs` if `prev_cs < 0`, else `prev_cs`; `prev_high = prev_cs × soc_share_high`;
  `prev_int = prev_cs − prev_high`; `prev_ins = soc_p_ins` if `prev_ins < 0`, else `prev_ins`.
- SOC: `n_bx = soc_p_biopsy`; `det_cs = soc_p_cs`; `det_ins = soc_p_ins`;
  `det_high = det_cs × soc_share_high`; cost = `n_bx × c_biopsy_sys`; dq = 0.
- PET: `n_bx = pet_p_biopsy`; `det_cs = pet_p_cs`; `det_ins = pet_p_ins`;
  `det_high = min(det_cs × pet_share_high, prev_high)`; cost = `pet_p_scan × c_pet + n_bx × c_biopsy_tgt`;
  dq = `du_pet_wait`.
- Both: `det_int = det_cs − det_high`.

Complications and diagnosis (both strategies):
- cost += `n_bx × (p_infect_hosp × c_infect_hosp + p_retention × c_retention + p_ed_visit × c_ed_visit)`
- dq += `n_bx × (du_biopsy + p_infect_hosp × du_infect + p_retention × du_retention)`
- dq += `(det_cs + det_ins) × du_diag`
- `c_diag` = cost at this point.

Initial state distribution v0:

| State | Share |
|---|---|
| LOW_AS_1 | det_ins × low_p_as |
| LOW_TX_1 | det_ins × (1 − low_p_as) |
| LOW_UND | max(0, prev_ins − det_ins) |
| INT_AS_1 | det_int × int_p_as |
| INT_TX_1 | det_int × (1 − int_p_as) |
| INT_UND | max(0, prev_int − det_int) |
| HIGH_TX_1 | det_high |
| HIGH_UND | max(0, prev_high − det_high) |
| NOPCA | 1 − sum of the above |
| all other states | 0 |

Immediate treatment cost: cost += `(v0[LOW_TX_1] + v0[INT_TX_1]) × lowint_c + v0[HIGH_TX_1] × high_c`;
`c_tx0` = cost − c_diag. The decision-tree cost and QALY loss are **not discounted** (time 0).

Additional decision-tree outputs: `n_bx`, `det_cs`, `det_ins`, `det_int`, `det_high`, `prev_cs`,
`und_cs = v0[INT_UND] + v0[HIGH_UND]`, `und_ins = v0[LOW_UND]`,
`treated_now = v0[LOW_TX_1] + v0[INT_TX_1] + v0[HIGH_TX_1]`, `n_infect = n_bx × p_infect_hosp`,
`avoided_bx = 1 − n_bx` for PET and 0 for SOC.

## 5. Markov states

In this order (with da = 7, dp = 9: 56 states):

1. NOPCA, LOW_UND, INT_UND, HIGH_UND
2. For g in (LOW, INT): g_AS_1 … g_AS_da, g_AS_L
3. For g in (LOW, INT, HIGH): g_TX_1 … g_TX_(dp+1), g_TX_L
4. MET, DEAD_PCA, DEAD_OC

Groups: AS = all states containing `_AS_`; TX = all containing `_TX_`; UNDIAG = NOPCA, LOW_UND, INT_UND,
HIGH_UND; ALIVE = all except DEAD_PCA and DEAD_OC (MET is alive).

## 6. Disease transitions (conditional on surviving other causes)

Annual probabilities:
- `m_LOW = p_from_rate(r_met_low)`, `m_INT = p_from_rate(r_met_int)`, `m_HIGH = p_from_rate(r_met_high)`
- AS: `mAS_LOW = m_LOW`, `mAS_INT = p_from_rate(r_met_int × hr_as_int)`
- `d_low`, `d_cs` = `p_det_und_low`, `p_det_und_cs` (or the `_late` values, see 3.4)

Each row lists the "moves"; the probabilities are **added** (not competing hazards). If the sum of moves
exceeds 1, all moves are divided by their sum. The remaining probability (1 − sum) goes to the "stay" target,
which is the state itself unless stated otherwise.

| From | Moves | Stay target |
|---|---|---|
| NOPCA | none | NOPCA |
| LOW_UND | LOW_AS_1: d_low × low_p_as; LOW_TX_1: d_low × (1 − low_p_as); MET: p_from_rate(r_met_low × hr_und_low) | LOW_UND |
| INT_UND | INT_AS_1: d_cs × (1 − p_upgrade_late) × int_p_as; INT_TX_1: d_cs × (1 − p_upgrade_late) × (1 − int_p_as); HIGH_TX_1: d_cs × p_upgrade_late; MET: p_from_rate(r_met_int × hr_und_int) | INT_UND |
| HIGH_UND | HIGH_TX_1: d_cs; MET: p_from_rate(r_met_high × hr_und_high) | HIGH_UND |
| g_AS_k (k < da) | g_TX_1: p_as_to_tx; MET: mAS_g | g_AS_(k+1) |
| g_AS_da | g_TX_1: p_as_to_tx; MET: mAS_g | g_AS_L |
| g_AS_L | g_TX_1: p_as_to_tx; MET: mAS_g | g_AS_L |
| g_TX_k (k ≤ dp) | MET: m_g | g_TX_(k+1) |
| g_TX_(dp+1) | MET: m_g | g_TX_L |
| g_TX_L | MET: m_g | g_TX_L |
| MET | DEAD_PCA: p_from_rate(r_death_met) | MET |
| DEAD_PCA, DEAD_OC | absorbing | – |

Call this disease matrix `T0` (rows: from, columns: to). For `det_switch_year > 0`, a second matrix `T0L`
is built with the late detection probabilities.

## 7. Cycle mechanics

For cycle t = 1 … n_cycles:
- `age = start_age + t − 1`; `q = q[min(age, 100)]`.
- Full transition matrix `T`: for every alive row i: `T[i, ·] = (1 − q) × T0[i, ·]`, and
  `T[i, DEAD_OC] += q`. Dead rows: identity.
  (Other-cause death is applied first; disease transitions are conditional on survival.)
- Event matrix `Te`: like `T`, but every disease move whose target is **not** MET, DEAD_PCA or DEAD_OC is
  redirected to the origin state (i.e. tunnel progression, detection and AS→TX are treated as happening at
  the end of the cycle; metastasis and death during the cycle).
- `flow[i, j] = v[i] × T[i, j]`; `v_new = column sums of flow`.
- Mid-cycle occupancy: `vm = 0.5 × (v + v %*% Te)`.
- Use `T0L` instead of `T0` (for both T and Te) when `det_switch_year > 0` and `t > det_switch_year`.

Consequence: men entering AS_1 or TX_1 during cycle t first count in these states in cycle t + 1; the initial
distribution v0 counts in cycle 1.

## 8. State rewards per cycle

Annual cost `c_s` and decrement `dec_s` per state (all other states 0):

| State | Cost | Decrement |
|---|---|---|
| g_AS_1 | c_as_year1 | du_as |
| g_AS_k, k = 2 … da | c_as_year | du_as |
| g_AS_L | c_as_late | du_as if late_keep, else 0 |
| LOW_TX_1, INT_TX_1 | 0 (episode cost charged at entry) | lowint_du1 |
| HIGH_TX_1 | 0 | high_du1 |
| g_TX_k, k = 2 … dp+1 | c_fu_year | du_tx_longterm |
| g_TX_L | c_as_late | du_tx_longterm if late_keep, else 0 |
| MET | c_met_year | (utility set directly, see below) |

Utility in cycle t, with `ub = u_age(age + 0.5)`:
- `mult_decrements = TRUE`: `u_s = ub × (1 − dec_s)` for alive states; `FALSE`: `u_s = ub − dec_s`.
- Override: `u_MET = u_met` (not age-adjusted, in both modes). Dead states: 0.

## 9. Events per cycle

From `flow` of cycle t:
- `new_met = sum_i flow[i, MET] − flow[MET, MET]`
- `new_pcad = flow[MET, DEAD_PCA]`
- `to_lowint_tx` = flows into LOW_TX_1 from LOW_UND and from all LOW_AS_* states (incl. LOW_AS_L)
  + flows into INT_TX_1 from INT_UND and from all INT_AS_* states
- `to_high_tx` = flows into HIGH_TX_1 from HIGH_UND and from INT_UND
- `new_diag` = flows LOW_UND → {LOW_AS_1, LOW_TX_1} + INT_UND → {INT_AS_1, INT_TX_1, HIGH_TX_1}
  + HIGH_UND → HIGH_TX_1
- `late_bx = new_diag × bx_per_late_diag`
- Repeat-biopsy unit cost `rebx_cost = c_biopsy_sys + p_infect_hosp × c_infect_hosp + p_retention × c_retention
  + p_ed_visit × c_ed_visit`; unit QALY loss `rebx_dq = du_biopsy + p_infect_hosp × du_infect
  + p_retention × du_retention`.
- Event cost `ev_c = to_lowint_tx × lowint_c + to_high_tx × high_c + new_pcad × c_eol_pca + late_bx × rebx_cost`.
- Event QALY loss `ev_dq = new_diag × du_diag + late_bx × rebx_dq`.
- PSA follow-up, only if t ≤ n_psa_fu_years: `fu_c = (sum of v over UNDIAG, start of cycle) × c_psa_fu_year`;
  `rebx = avoided_bx × p_rebx_neg / n_psa_fu_years`; `fu_c += rebx × rebx_cost`; `ev_dq += rebx × rebx_dq`.
  Otherwise `fu_c = 0`, `rebx = 0`.
- If `mult_decrements`: `ev_dq = ev_dq × ub`.

## 10. Accumulation

Start: `cost = c0` (decision-tree cost), `qaly = −dq0 × m0` with `m0 = u_age(start_age)` if
`mult_decrements`, else 1; `ly = 0`.

Per cycle, with `dc = (1 + disc_c)^−(t − 0.5)` and `de = (1 + disc_e)^−(t − 0.5)`:
- `cost += dc × (sum_s vm_s × c_s + ev_c + fu_c)`
- `qaly += de × (sum_s vm_s × u_s − ev_dq)`
- `ly += de × sum over ALIVE of vm_s` (life years are **discounted**)
- Cost components (all discounted with dc): `c_as` = AS-state costs; `c_fu` = TX-state costs;
  `c_met` = vm_MET × c_met_year; `c_tx_later` = to_lowint_tx × lowint_c + to_high_tx × high_c;
  `c_eol` = new_pcad × c_eol_pca; `c_psafu` = fu_c + late_bx × rebx_cost.
- Counters (undiscounted sums): `met += new_met`, `pca_death += new_pcad`,
  `tx_later += to_lowint_tx + to_high_tx`, `late_diag += new_diag`.
- Trace: row 0 = v0, row t = v_new.

`run(strategy)` returns cost, qaly, ly, met, pca_death, tx_later, late_diag, `diag_cost = c0`,
`diag_dq = dq0`, the cost components, `c_diag`, `c_tx0` and the decision-tree outputs.

`compare()`: `d_cost = cost_PET − cost_SOC`, `d_qaly = qaly_PET − qaly_SOC`,
`icer = d_cost / d_qaly` if |d_qaly| > 1e-12 else +Inf, `nmb100 = 100000 × d_qaly − d_cost`,
`nmb150 = 150000 × d_qaly − d_cost`.

## 11. Deterministic analyses

### 11.1 Threshold scan payment
For WTP w ∈ {50,000, 100,000, 150,000}: `f(x) = d_qaly × w − d_cost` with `c_pet = x`. If f(0) < 0 → 0;
if f(20,000) > 0 → +Inf; else root on [0, 20,000] (Python: Brent, xtol = 1). Because cost is linear in
`c_pet`, the exact root is `c_pet + NMB_w / pet_p_scan`; the R implementation should use a tight tolerance
or the closed form and check both.

### 11.2 QALY decomposition
Decrement groups: Biopsy and complications (du_biopsy, du_infect, du_retention); Cancer diagnosis (du_diag);
Active surveillance (du_as); First year after radical treatment (du_tx_year1_rp, du_tx_year1_rt, du_adt);
Post-recovery years 2–10 (du_tx_longterm). For each group: loss_s = QALY with the group set to 0 − base QALY;
contribution = loss_SOC − loss_PET. Additional rows: "Survival and metastatic disease" = QALYs with all
groups set to 0 (contribution PET − SOC), and "Total" = base QALYs (contribution PET − SOC).

### 11.3 Scenarios (45 plus base case)
Each scenario modifies the base parameters as listed; output per scenario: the `fmt` set (11.9) plus
`thr100`, `thr150` (11.1).

| # | Scenario | Parameter changes |
|---|---|---|
| 0 | Base case | – |
| 1 | Intention-to-treat population | prev_cs = 51/294, prev_ins = 105/294, soc_p_biopsy = 294/329, soc_p_cs = 51/329, soc_p_ins = 105/329, pet_p_scan = 329/331, pet_p_biopsy = 165/331, pet_p_cs = 39/331, pet_p_ins = 46/331 |
| 2 | Prespecified per-protocol population | soc_p_cs = 47/255, pet_p_cs = 27/236 |
| 3 | Equal csPCa detection | pet_p_cs = soc_p_cs, pet_share_high = soc_share_high |
| 4 | Missed csPCa diagnosed slowly | p_det_und_cs = 0.065 |
| 5 | Missed csPCa diagnosed quickly | p_det_und_cs = 0.50 |
| 6 | No excess hazard for missed csPCa | hr_und_int = hr_und_high = 1.0 |
| 7 | PIVOT risk-group HRs | hr_und_int = 1/0.53, hr_und_high = 1/0.64 |
| 8 | HRs as in Privé et al. | hr_und_low = 1.85, hr_und_int = 2.38, hr_und_high = 2.70 |
| 9 | Undetected ISUP 1: PIVOT low-risk HR | hr_und_low = 1/0.74 |
| 10 | Undetected ISUP 1: pooled PIVOT HR | hr_und_low = 1/0.63 |
| 11 | Two biopsies per later diagnosis | bx_per_late_diag = 2 |
| 12 | Undetected ISUP 1 diagnosed 20%/y | p_det_und_low = 0.20 |
| 13 | No utility decrement for AS | du_as = 0 |
| 14 | Keeney et al. EQ-5D decrements | du_as = 0.10, du_tx_longterm = 0.14, du_tx_year1_rp = 0.12, du_tx_year1_rt = 0.17 |
| 15 | Lifelong AS and post-recovery decrements | late_keep = TRUE |
| 16 | No utility loss from biopsy, diagnosis, AS or treatment | du_as, du_tx_longterm, du_tx_year1_rp, du_tx_year1_rt, du_adt, du_biopsy, du_diag, du_infect, du_retention = 0 |
| 17 | No upgrading of late-diagnosed missed csPCa | p_upgrade_late = 0 |
| 18 | 50% upgrading | p_upgrade_late = 0.5 |
| 19 | Negative repeat biopsy 25% | p_rebx_neg = 0.25 |
| 20 | Negative repeat biopsy 50% | p_rebx_neg = 0.50 |
| 21 | All PSMA-arm biopsies with systematic cores | c_biopsy_tgt = c_biopsy_sys |
| 22 | All ISUP 1 managed with AS | low_p_as = 1.0 |
| 23 | PSMA PET/CT at Dutch price | c_pet = 1250 |
| 24 | Lowest-paid agent | c_pet = C_PET_LO |
| 25 | Highest-paid agent | c_pet = C_PET_HI |
| 26 | Office-based biopsies only | c_biopsy_sys = systematic office, c_biopsy_tgt = PSMA-arm office |
| 27 | Hospital-outpatient biopsies only | c_biopsy_sys = systematic HOPD, c_biopsy_tgt = PSMA-arm HOPD |
| 28 | Pathology paid per specimen (CPT 88305) | c_biopsy_sys = 2674.695, c_biopsy_tgt = 2461.377590909091 (3.8) |
| 29 | PI-RADS 3 subgroup | soc_p_cs = 29/149, pet_p_cs = 24/176 |
| 30 | PI-RADS 2 subgroup | soc_p_cs = 22/180, pet_p_cs = 15/155 |
| 31 | 2-year horizon | max_age = start_age + 2 |
| 32 | 10-year horizon | max_age = start_age + 10 |
| 33 | No discounting | disc_c = disc_e = 0 |
| 34 | 5% discounting | disc_c = disc_e = 0.05 |
| 35 | Start age 70 | start_age = 70 |
| 36 | Metastatic cost 53,920 | c_met_year = C_MET_LO |
| 37 | Metastatic cost 99,790 | c_met_year = C_MET_HI |
| 38 | Prostate cancer-related treatment costs, per year | c_rp, c_rt, c_rp_high, c_rt_adt = C_TX_PCA_YEAR |
| 39 | Prostate cancer-related treatment costs, cumulative | c_rp, c_rt, c_rp_high, c_rt_adt = C_TX_PCA_CUM (c_fu_year unchanged) |
| 40 | Follow-up cost after treatment, Yun supplement | c_fu_year = to_2026(1776, 2020) = 2030 |
| 41 | Low-overtreatment management | low_p_as = 0.95, int_p_as = 0.40 |
| 42 | Multiplicative utility decrements | mult_decrements = TRUE |
| 43 | Detection only during 3-year follow-up | det_switch_year = 3 |
| 44 | Pessimistic composite | hr_und_low = 1.85, hr_und_int = hr_und_high = 3.0, p_det_und_low = 0.20, du_as = 0, du_tx_longterm = 0.02, p_det_und_cs = 0.065, p_upgrade_late = 0.5, c_pet = C_PET_HI, biopsy costs office (as 26), bx_per_late_diag = 2 |
| 45 | Optimistic composite | hr_und_int = hr_und_high = 1.0, p_det_und_low = 0.02, late_keep = TRUE, c_pet = C_PET_LO, biopsy costs HOPD (as 27) |

Scenario names in the output must match `results/scenarios.csv` exactly (copy them from there).

### 11.4 One-way sensitivity analysis
Each parameter set to low and high value, all others at base. Output per parameter: lo, hi, nmb_lo, nmb_hi,
icer_lo, icer_hi, dq_lo, dq_hi, dc_lo, dc_hi, `swing = |nmb_hi − nmb_lo|` (NMB at 100,000); sorted by
swing, descending. `dsa_min_nmb` = smallest of all nmb_lo and nmb_hi.

| Parameter | Low | High |
|---|---|---|
| c_pet | C_PET_LO | C_PET_HI |
| c_biopsy_sys | systematic office | systematic HOPD |
| c_biopsy_tgt | PSMA-arm office | PSMA-arm HOPD |
| pet_p_cs | 0.0893 | 0.1603 |
| soc_p_cs | 0.1341 | 0.2212 |
| pet_p_ins | 0.1077 | 0.1842 |
| soc_p_ins | 0.3047 | 0.4132 |
| pet_p_biopsy | 0.4550 | 0.5633 |
| p_det_und_cs | 0.065 | 0.50 |
| hr_und_cs (hr_und_int and hr_und_high jointly) | 1.0 | 3.0 |
| r_met_int | rate_from_cum(0.05, 15) | rate_from_cum(0.15, 15) |
| r_met_high | rate_from_cum(0.10, 15) | rate_from_cum(0.30, 15) |
| r_met_low | rate_from_cum(0.02, 15) | rate_from_cum(0.08, 15) |
| hr_und_low | 1.0 | 2.0 |
| p_det_und_low | 0.02 | 0.20 |
| du_as | 0 | 0.10 |
| dur_as | 4 | 10 |
| du_tx_longterm | 0.02 | 0.14 |
| dur_post | 4 | 14 |
| du_tx_year1_rp | 0.12 | 0.33 |
| du_diag | 0 | 0.033 |
| du_biopsy | 0.003 | 0.012 |
| u_met | 0.55 | 0.80 |
| low_p_as | 0.40 | 0.80 |
| int_p_as | 0.05 | 0.40 |
| c_met_year | C_MET_LO | C_MET_HI |
| c_as_year | to_2026(800, 2025) = 820 | to_2026(1500, 2025) = 1,530 |
| c_rp | to_2026(0.7 × 16991, 2023) = 12,830 | to_2026(1.3 × 16991, 2023) = 23,820 |
| c_rt | to_2026(0.7 × 24604, 2023) = 18,570 | to_2026(1.3 × 24604, 2023) = 34,490 |
| c_fu_year | to_2026(700, 2025) = 710 | to_2026(3000, 2025) = 3,060 |
| p_infect_hosp | 0 | 0.014 |
| c_infect_hosp | 10,590 | 23,360 |
| r_death_met | rate_from_cum(0.5, 6) | rate_from_cum(0.5, 3) |
| discount (disc_c and disc_e jointly) | 0 | 0.05 |
| p_upgrade_late | 0 | 0.50 |
| p_rebx_neg | 0 | 0.5 |
| p_as_to_tx | 0.04 | 0.10 |
| p_retention | 0.003 | 0.016 |
| bx_per_late_diag | 1 | 2 |

### 11.5 Two-way analysis
`c_pet` ∈ {1000, 1500, …, 8000} × `p_det_und_cs` ∈ {0.15, 0.30, 0.50}; output icer, nmb100, d_qaly, d_cost.

### 11.6 Hazard-ratio analyses
- Roots (NMB at 100,000 and d_qaly equal to 0) for `hr_und_low` on [1, 3] and for `hr_und_int = hr_und_high`
  on [1, 20]; "none" if there is no sign change at the interval ends.
- Series `hr_und_low` ∈ {1.0, 1.25, 1.5, 1.85, 2.0, 2.5, 3.0}: d_cost, d_qaly, icer, nmb100, thr100, thr150,
  d_met = met_PET − met_SOC.
- Series `hr_und_int = hr_und_high` ∈ {1.0, 1.25, 1/0.63, 2.0, 2.5, 2.56, 3.0}: d_cost, d_qaly, icer, nmb100,
  thr100, d_met.

### 11.7 Time horizons and starting age
- Horizons 2, 5, 10, 20 years (`max_age = start_age + years`) and lifetime (`max_age = 100`): `fmt` set.
- Six-month window (no Markov cycle), per strategy from the decision tree:
  - `F6_RP = (0.33×2 + 0.23×4)/(0.33×2 + 0.23×10)`, `F6_RT = (0.27×2 + 0.22×4)/(0.27×2 + 0.22×10)`
  - `as_share = v0[LOW_AS_1] + v0[INT_AS_1]`; `lowint_tx = v0[LOW_TX_1] + v0[INT_TX_1]`; `high_tx = v0[HIGH_TX_1]`;
    `undiag = v0` summed over UNDIAG
  - `d_lowint = p_rp_given_tx × du_tx_year1_rp × F6_RP + (1 − p_rp_given_tx) × du_tx_year1_rt × F6_RT`
  - `d_high = high_p_rp × du_tx_year1_rp × F6_RP + (1 − high_p_rp) × (du_tx_year1_rt × F6_RT + 0.5 × du_adt)`
  - `cost6 = c0 + 0.5 × as_share × c_as_year1 + 0.5 × undiag × c_psa_fu_year`
  - `qloss6 = dq0 + lowint_tx × d_lowint + high_tx × d_high + 0.5 × as_share × du_as`, × u_age(start_age) if
    `mult_decrements`
  - Row: d_cost = cost6_PET − cost6_SOC; d_qaly = qloss6_SOC − qloss6_PET; nmb100 accordingly; events 0.
- Starting ages 55, 61, 65, 70, 75: `fmt` set plus thr100.

### 11.8 Additional strategies (exploratory)
Run with the PET strategy machinery and modified parameters:
- Random selection: `c_pet = 0`, `pet_p_cs = pet_p_biopsy × soc_p_cs`, `pet_p_ins = pet_p_biopsy × soc_p_ins`,
  `pet_share_high = soc_share_high`, `c_biopsy_tgt = c_biopsy_sys`.
- No immediate biopsy: `pet_p_biopsy = pet_p_cs = pet_p_ins = c_pet = 0`.
- Table rows (strategy: SOC, PET, random, no immediate biopsy) with cost, qaly, ly, met, pca_death, biopsies
  (= n_bx), nmb100 = 100000 × qaly − cost, for six settings: base; p_det_und_cs = 0.065;
  hr_und_int = hr_und_high = 3.0; the latter plus p_det_und_cs = 0.065 and p_upgrade_late = 0.5; no utility
  loss (as scenario 16); hr_und_low = 1/0.63.
- PET vs random (base): d_cost, d_qaly, icer, `pet_value_100k = c_pet + 100000 × d_qaly − d_cost`,
  rnd_det_cs = pet_p_biopsy × soc_p_cs, rnd_det_ins = pet_p_biopsy × soc_p_ins.

### 11.9 Output set `fmt`
soc_cost, pet_cost, soc_qaly, pet_qaly, soc_ly, pet_ly, d_cost, d_qaly, icer, nmb100, nmb150, soc_met, pet_met,
soc_pcad, pet_pcad, soc_bx, pet_bx (= n_bx), soc_det_cs, pet_det_cs, soc_det_ins, pet_det_ins, pet_und_cs,
soc_und_cs, soc_diag_cost, pet_diag_cost (= c0, incl. immediate treatment), soc_treated_now, pet_treated_now,
soc_tx_later, pet_tx_later.

### 11.10 Absolute results per strategy
Costs, QALYs and life years per strategy and their difference, discounted and undiscounted (`disc_c = disc_e = 0`), and
events (`base_case_strategies.csv`).

### 11.11 Break-even treatment cost
Common factor on c_rp, c_rt, c_rp_high and c_rt_adt at which d_cost = 0 (root on [0, 2]); repeated with c_fu_year
scaled by the same factor.

## 12. Probabilistic sensitivity analysis

10,000 draws; all parameters not listed stay at base. Helper distributions (parameterised by mean m and SD s):
- `beta_ms(m, s)`: s = min(s, 0.98 × sqrt(m(1 − m))); k = m(1 − m)/s² − 1; Beta(m k, (1 − m) k).
- `gamma_ms(m, s)`: Gamma(shape = (m/s)², scale = s²/m).
- `lnorm(m, sdlog)`: exp(Normal(ln m, sdlog)) (median m).

| Parameter(s) | Distribution |
|---|---|
| (soc_p_cs, soc_p_ins, rest) | Dirichlet(51, 105, 138) |
| (pet_p_cs, pet_p_ins, rest) | Dirichlet(39, 46, 239); then pet_p_cs = min(pet draw, soc_p_cs draw), pet_p_ins = min(pet draw, soc_p_ins draw) |
| pet_p_biopsy | Beta(165, 159) |
| soc_share_high | Beta(16, 35) |
| pet_share_high | Beta(14, 25) |
| p_infect_hosp, p_retention, p_ed_visit, low_p_as, int_p_as, p_rp_given_tx, high_p_rp, p_as_to_tx, p_det_und_low, p_det_und_cs, du_as, du_tx_year1_rp, du_tx_year1_rt, du_tx_longterm, du_adt, du_biopsy, du_diag, du_infect, du_retention, p_upgrade_late | beta_ms(base, 0.25 × base) |
| u_base | beta_ms(0.82, 0.03) |
| u_met | beta_ms(0.68, 0.06) |
| hr_as_int | lnorm(1.5, 0.25) |
| hr_und_low | lnorm(1.0, 0.314); 0.314 = ln(1.85)/1.96 |
| hr_und_int = hr_und_high (same draw) | lnorm(1/0.63, 0.245) |
| r_met_low, r_met_int, r_met_high, r_death_met | gamma_ms(base, 0.3 × base) |
| dur_as | gamma_ms(7, 2), clipped to [1, 20] (then rounded in the model, section 2) |
| dur_post | gamma_ms(9, 3), clipped to [0, 25] |
| c_pet, c_biopsy_sys, c_biopsy_tgt, c_infect_hosp, c_retention, c_ed_visit, c_as_year1, c_as_year, c_as_late, c_rp, c_rt, c_rp_high, c_rt_adt, c_fu_year, c_met_year, c_eol_pca, c_psa_fu_year | gamma_ms(base, 0.2 × base) |

Outputs: per draw d_cost, d_qaly, soc_qaly, pet_qaly; mean and 2.5/97.5% quantiles of d_cost and d_qaly
(Python uses linear interpolation of quantiles = R `type = 7`); P(cost-effective) at 50k/100k/150k
(INB > 0); P(d_qaly > 0); P(d_cost < 0); quadrant shares (NE, SE, NW, SW with strict inequalities); CEAC for
WTP 0, 10,000, …, 300,000.

Python seed: `numpy.random.default_rng(20261021)`. R cannot reproduce these draws; for the exact comparison,
read `psa_draws.csv`. R's own draws: seed 20261118 (Mersenne-Twister, inversion, rejection sampling; R 4.6.2). The
results reported in the manuscript are those of R's own draws.

### 12.1 Alternative assumptions for the HR of undetected low-grade cancer
The probabilistic analysis is repeated with `hr_und_low` replaced and all other draws unchanged. With z = ln(hr_und_low draw)/0.314:
exp(0.25 z); exp(0.54 z); exp(0.54 z)/0.74 (median 1.35); exp(|0.25 z|) (half-normal, v6); fixed 1.0, 1.35, 1.5 and
2.0. Output: mean HR and the summary measures above, per variant (`psa_hr_variants.csv`).

## 13. Value of information

- `INB_i = d_qaly_i × w − d_cost_i`; `EVPI = mean(max(INB, 0)) − max(mean(INB), 0)`.
- EVPPI (Strong, Oakley & Brennan 2014): regress INB on the parameter group with a GAM, g = fitted values,
  `EVPPI = mean(max(g, 0)) − max(mean(g), 0)`. Python model: tensor-product smooth of the first two parameters
  of the group (6 × 6 basis functions) plus a univariate smooth (8 basis functions) for each further parameter
  (pygam `LinearGAM`, default penalty). R: `mgcv::gam(INB ~ te(x1, x2, k = c(6, 6)) + s(x3, k = 8) + …)`;
  agreement within about ±10% of EVPI or ±US$5 is acceptable.
- Groups (parameter order matters for the tensor term):
  - PRIMARY2 diagnostic outcomes: soc_p_cs, soc_p_ins, pet_p_cs, pet_p_ins, pet_p_biopsy, soc_share_high, pet_share_high
  - Missed and undetected cancer: hr_und_low, p_det_und_low, hr_und_int, p_det_und_cs, p_upgrade_late
  - Metastasis and survival rates: r_met_low, r_met_int, r_met_high, r_death_met, hr_as_int
  - Treatment allocation: low_p_as, int_p_as, p_rp_given_tx, high_p_rp, p_as_to_tx
  - Utilities and decrement durations: du_as, dur_as, du_tx_year1_rp, du_tx_year1_rt, du_adt, du_tx_longterm, dur_post, du_biopsy, du_diag, u_base, u_met
  - Costs: c_pet, c_biopsy_sys, c_biopsy_tgt, c_as_year1, c_as_year, c_as_late, c_rp, c_rt, c_rp_high, c_rt_adt, c_fu_year, c_met_year, c_eol_pca, c_psa_fu_year
  - Biopsy complications: p_infect_hosp, p_retention, p_ed_visit, du_infect, du_retention, c_infect_hosp, c_retention, c_ed_visit

## 14. Verification checks (to be reproduced in R)

| ID | Check | Pass criterion |
|---|---|---|
| V1 | Identical strategies (pet_p_biopsy = 1, PET detection = SOC detection, pet_share_high = soc_share_high, c_pet = 0, c_biopsy_tgt = c_biopsy_sys) | |d_cost| < 1e-6, |d_qaly| < 1e-9 |
| V2 | Trace rows sum to 1, no negative occupancy (both strategies) | |1 − sum| < 1e-12, min ≥ −1e-15 |
| V3 | Cancer-free cohort (soc_p_cs = soc_p_ins = 0, no discounting, c_biopsy_sys = 0), SOC: ly equals life-table LE with half-cycle: sum over a = 61…99 of l_a (1 − q_a/2), l_61 = 1, l_(a+1) = l_a (1 − q_a) | difference < 1e-6 |
| V4 | c_pet 4,000 → 5,000 raises d_cost by 1,000 | ±1e-6 |
| V5 | PET metastases increase with hr_und_int = hr_und_high ∈ {1, 1.59, 2, 3, 5}; SOC unchanged | monotone; SOC difference < 1e-12 |
| V6 | Equal detection (pet_p_cs, pet_p_ins, pet_share_high = SOC values) → equal metastases | < 1e-12 |
| V7 | QALY decomposition components sum to total | < 1e-9 |
| E1/E2 | Cohort starting in INT_TX_1 / HIGH_TX_1, disease matrix without mortality, 15 cycles: cumulative MET | 9.0% / 20.0% (±0.2 pp) |
| E3 | Cohort starting in LOW_AS_1 at age 61 with mortality, 15 cycles: cumulative flow AS → TX | report (Python: see validation.csv) |
| E4 | Median time to diagnosis of missed csPCa = ln 0.5 / ln 0.75 | 2.41 years |
| E5 | ICER with the Privé et al. HRs (scenario 8) | report |
| E6 | PET strategy, base: cumulative diagnoses of missed csPCa (INT_UND → {INT_AS_1, INT_TX_1, HIGH_TX_1} + HIGH_UND → HIGH_TX_1) over 3 and 5 cycles, divided by the time-0 share in UNDIAG | report |

## 15. Reference values (Python v7.1, base case)

Decision tree (time 0):

| | SOC | PET |
|---|---|---|
| NOPCA | 0.469387755102 | 0.469387755102 |
| LOW_UND / INT_UND / HIGH_UND | 0 / 0 / 0 | 0.215167548501 / 0.04188712522 / 0.011211892164 |
| LOW_AS_1 / INT_AS_1 | 0.214285714286 / 0.02380952381 | 0.085185185185 / 0.015432098765 |
| LOW_TX_1 / INT_TX_1 / HIGH_TX_1 | 0.142857142857 / 0.095238095238 / 0.054421768707 | 0.056790123457 / 0.061728395062 / 0.043209876543 |
| c_diag | 2,150.520909 | 5,237.395278 |
| c0 (incl. immediate treatment) | 8,936.299820 | 9,095.772562 |
| dq0 | 0.0149757622 | 0.0074950578 |

Selected trace values:

| t | Strategy | NOPCA | INT_UND | INT_TX_2 | MET | DEAD_PCA | DEAD_OC |
|---|---|---|---|---|---|---|---|
| 1 | SOC | 0.4635987959 | 0 | 0.0934739661 | 0.0028081303 | 0 | 0.012333 |
| 1 | PET | 0.4635987959 | 0.0306170754 | 0.0605849781 | 0.0030287541 | 0 | 0.012333 |
| 10 | SOC | 0.3949195846 | 0 | 0.0007189736 | 0.0117370495 | 0.0119626475 | 0.1579127761 |
| 10 | PET | 0.3949195846 | 0.0017369348 | 0.0012015895 | 0.0121542329 | 0.0125695508 | 0.1578701447 |
| 39 | SOC | 0.0060119625 | 0 | 9.942e-07 | 0.0001764374 | 0.0390278044 | 0.9492068513 |
| 39 | PET | 0.0060119625 | 4.3e-09 | 1.033e-06 | 0.0001788526 | 0.0403095802 | 0.947952112 |

Totals:

| | SOC | PET |
|---|---|---|
| cost | 31,674.875396 | 31,846.862081 |
| qaly | 11.41114903 | 11.47730538 |
| ly (discounted) | 14.67697807 | 14.66694566 |
| met | 0.05295471 | 0.05456939 |
| pca_death | 0.03902780 | 0.04030958 |
| tx_later | 0.16404508 | 0.20711042 |
| late_diag | 0.00000000 | 0.17412098 |
| c_as | 1,683.545284 | 1,129.533269 |
| c_fu | 5,077.530455 | 3,757.366563 |
| c_met | 12,258.633758 | 12,692.179664 |
| c_tx_later | 2,857.544647 | 3,682.614441 |
| c_eol | 262.427184 | 271.815548 |
| c_psafu | 598.894249 | 1,217.580034 |

d_cost = 171.98668458; d_qaly = 0.066156345145; NMB100 = 6443.64782995; threshold payments
7,316.79 / 10,624.61 / 13,932.43 (Brent, tolerance US$1). Full reference outputs: `tests/reference_python/`.

## 16. Observations (for discussion, not changed)

1. **Moves added, not competing.** In the UND and AS states, detection/conversion and metastasis
   probabilities are added within a cycle (section 6). A man cannot both be diagnosed and metastasise in the
   same cycle; with annual probabilities ≤0.25 and ≤0.03 the effect is small. Alternative: competing hazards.
2. **Utility in metastatic disease** is a fixed 0.68 at all ages and in both decrement modes, whereas all
   other states follow the age norm. The gap to the norm therefore shrinks with age (0.14 up to age 65,
   0.04 at age 99.5); it never becomes negative within the horizon. Worth one sentence in the Methods.
3. **Timing of later treatment.** Later treatment episode costs are discounted at mid-cycle of the cycle of
   entry, while the first-year treatment decrement starts in the following cycle (entry at the cycle end).
   Initial treatment costs and decrements are consistent (time 0 and cycle 1).
4. **Life years** in all outputs are discounted at the QALY rate. If the manuscript reports undiscounted life
   years anywhere (e.g. the undiscounted difference of −6.2 days in `modelchecks.py`), the two must not be mixed.
5. **PSA follow-up** cost (US$450/y, 3 years) applies to all men without a cancer diagnosis in both
   strategies, including SOC men with a negative biopsy; the amount declines as men are diagnosed or die
   (start-of-cycle occupancy, not mid-cycle). This matches the Methods ("All men without a cancer diagnosis").
6. **Repeat biopsies of PET-negative men** (`p_rebx_neg`) apply to `1 − n_bx` of the PET arm, i.e. also to the
   PET-positive men who were not biopsied (only in the ITT scenario relevant) and not to unbiopsied SOC men
   in the ITT scenario, although the Methods say these are "followed up similarly to PET-negative men".
7. **Integer durations in the probabilistic analysis.** `dur_as` and `dur_post` are drawn continuously but rounded to integers
   in the model, so the outcome is a step function of these parameters (relevant for EVPPI of the utility
   group only).
8. **Threshold payment** uses a root finder with tolerance US$1; since costs are linear in `c_pet`, the closed
   form (11.1) is exact.
9. **Emergency visits for infection.** Of the 4 emergency visits in ProBE-PC, 3 were for infection; they are costed as
   emergency visits without a QALY loss.
10. **ED visits** after biopsy carry a cost but no QALY loss (infection and retention do); consistent with
    Table 2? To be confirmed.
11. **Standard errors in the probabilistic analysis** follow the general rule (25% of the mean for probabilities), also for
   `p_infect_hosp`, although 1 event in 920 men is much less certain. The effect on the results is negligible.

## 17. Changes from v6

| # | Change | v6 | v7 |
|---|---|---|---|
| 1 | Utility decrements, base case | multiplicative (additive as scenario) | additive (multiplicative as scenario) |
| 2 | Price year | Medicare 2026, literature values in US$ 2025 | all US$ 2026 (3.6) |
| 3 | Active surveillance costs | US$1,260 / 1,150 (inflation factor too low) | US$1,350 / 1,230 |
| 4 | Infection with hospitalisation | 0.7% (range 0–1.5%) | 1/920 = 0.11% (0–1.4%) |
| 5 | Emergency department visits | 2.0% | 4/367 = 1.1% |
| 6 | Urinary retention, lower limit | 0.5% | 0.3% (base case 1.5% unchanged) |
| 7 | Infection hospitalisation cost | US$9,000 (5,900–19,100) | US$10,940 (10,590–23,360) |
| 8 | Metastatic disease, range | US$45,400–98,000 | US$53,920–99,790 (both inflated) |
| 9 | Probabilistic analysis, HR of undetected low-grade cancer | half-normal on the log scale, SD 0.25, ≥1 | log-normal, median 1.0, SD 0.314 |
| 10 | Scenarios | 42 | 43: transrectal complication rates removed, two with prostate cancer-related treatment costs added |
| 11 | New outputs | – | 11.10, 11.11, 12.1 |

Model structure, all other inputs and the random seeds are unchanged.

## 18. Changes from v7 (v7.1)

| # | Change | v7 | v7.1 |
|---|---|---|---|
| 1 | Pathology payment per biopsy episode | CPT 88305 per specimen (14 or 11 × US$70.14) | HCPCS G0416 once per patient (US$356.72) |
| 2 | Biopsy episode, systematic / PSMA arm | US$2,675 / 2,461 | US$2,125 / 2,049 |
| 3 | Scenarios | 43 | 45: pathology paid per specimen (v7 base case) and follow-up cost of the Yun supplement added |
| 4 | One-way range of `pet_p_cs` | 0.0923–0.1535 (origin unclear) | 0.0893–0.1603 (Wilson 95% CI of 39/324, like the other PRIMARY2 ranges) |
| 5 | Urinary retention per biopsy | 0.015 (Stefanova only) | 23/2055 = 0.0112, pooled from three transperineal series |
| 6 | Follow-up cost after treatment | US$2,030 (Yun 2023 supplement, 1,776 in US$ 2020) | US$1,540 (Yun 2023 Table 2, 1,353 in US$ 2020) |

Model structure, all other inputs and the random seeds are unchanged.
