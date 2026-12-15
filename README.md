# PSMA PET/CT-directed biopsy versus systematic biopsy: cost-effectiveness analysis (PRIMARY2)

Model-based cost-utility analysis of [68Ga]Ga-PSMA-11 PET/CT-directed biopsy compared with systematic
transperineal biopsy in biopsy-naive men with suspected prostate cancer, based on the randomised PRIMARY2 trial
(Buteau et al., Lancet Oncol 2026;27:839–48). US healthcare sector perspective with Medicare payments.

> **Status:** model version 7.1 (15 December 2026), accompanying a manuscript in preparation for the *European
> Journal of Nuclear Medicine and Molecular Imaging*. Citation details will be added on publication. Reporting
> follows CHEERS 2022.

## Running the model

Open `primary2-cea.Rproj` in RStudio and source `run_all.R`, or from a terminal in this folder:

```
Rscript run_all.R
```

The model and the probabilistic analysis need base R only (developed and tested with R 4.6.2). The value-of-information analysis needs
`mgcv`, the result files `jsonlite`, the tests `testthat`. Results are written to `results/`. The complete run
takes about 6 minutes on a multi-core computer; the base case alone (`Rscript run_base.R`) takes a second.

## Structure

| File | Content |
| --- | --- |
| `R/params.R` | All base-case inputs, derived PET/CT and biopsy costs (sources in `docs/model_specification.md`, section 3) |
| `R/model.R` | Decision tree (diagnostic phase) and lifetime Markov cohort model; comparison of the two strategies |
| `R/scenarios.R` | The 45 scenarios and the ranges of the one-way sensitivity analysis |
| `R/analyses.R` | Threshold scan payment, QALY decomposition, one-way and two-way analyses, hazard-ratio analyses, time horizons, starting ages, break-even treatment cost, hypothetical comparator strategies, verification checks |
| `R/psa.R` | Probabilistic sensitivity analysis (distributions, sampling, summary, acceptability curve, alternative assumptions for the hazard ratio of undetected low-grade cancer) |
| `R/voi.R` | Expected value of perfect information, overall and by parameter group (GAM metamodel) |
| `R/figure_model.R` | Figure 1 (structure of the model), drawn from the decision tree and the input values |
| `R/reference.R` | Locates the reference results of the Python implementation for the tests |
| `data/lifetable_us_male_2023.csv` | US life table 2023, males (NCHS) |
| `run_base.R`, `run_analyses.R`, `run_psa.R`, `run_voi.R`, `run_figures.R` | Individual analyses and figures 1–4; `run_all.R` runs all of them |
| `tests/` | Comparison with the Python implementation (see «Verification») |
| `docs/model_specification.md` | Complete, language-independent description of the model: every input, equation and analysis |

## Model

**Population:** biopsy-naive men with PSA ≤20 ng/mL, clinical stage ≤cT2 and a PI-RADS 3 lesion or a PI-RADS 2
MRI with a clinical risk factor; cohort enters at age 61 (median age in PRIMARY2).

**Strategies:** *Systematic biopsy* – transperineal systematic biopsy for all men. *PSMA pathway* –
[68Ga]Ga-PSMA-11 PET/CT for all men; PRIMARY score 3–5: PSMA- and MRI-targeted transperineal biopsy;
score 1–2: PSA follow-up without biopsy. MRI precedes both strategies and is not costed.

**Structure:** a decision tree assigns each man to csPCa detected (ISUP 2 or ≥3), low-grade cancer detected,
csPCa missed, low-grade cancer undetected or no cancer, using the detection rates of the two trial arms
(completed-pathway population; intention-to-treat as a scenario). Control-arm detection is taken as prevalence;
the difference between the arms is modelled as missed or undetected cancer. A Markov model with annual cycles
follows the men to age 100: active surveillance and post-treatment follow-up are tunnel states that carry
utility decrements and costs for fixed durations; missed and undetected cancers can be diagnosed later and are
then managed like detected disease; all states can progress to metastatic disease and prostate cancer death;
other-cause mortality follows the US life table. Half-cycle correction applies to metastasis and death.

**Perspective, horizon, discounting:** US healthcare sector, Medicare national payment rates; lifetime; 3% per year for costs and QALYs. All costs are in US$ 2026 (literature values inflated with the CPI for medical care).

**Outcomes:** discounted costs, QALYs and life years per man; events per 1,000 men; incremental
cost-effectiveness ratio; net monetary benefit at US$50,000, 100,000 and 150,000 per QALY.

**Key inputs:**
- PRIMARY2: csPCa 51/294 (systematic) vs 39/324 (PSMA pathway); low-grade cancer 105/294 vs 46/324;
  165/324 biopsied in the PSMA pathway.
- PSMA PET/CT US$4,181: facility payment (APC 5594) US$1,460.92, professional component US$109.56,
  radiopharmaceutical US$2,610.48 (mean of [68Ga]Ga-gozetotide and [18F]piflufolastat); range across agents
  US$3,383–7,443.
- Biopsy episode (Medicare 2026, weighted mean: 50% office, 25% ambulatory surgical centre, 25% hospital outpatient): US$2,125
  (systematic) and US$2,049 (PSMA pathway); pathology billed once per patient with HCPCS G0416.
- Missed csPCa: metastasis hazard ratio 1.59 while undetected (PIVOT), diagnosed at 25% per year.
  Undetected low-grade cancer: no excess hazard, diagnosed at 5% per year.
- Utility decrements and durations from the ERSPC quality-of-life analysis (Heijnsdijk et al. 2012), subtracted
  from age-specific norms.

**Analyses:** base case; 45 scenarios including a pessimistic and an optimistic composite; one-way sensitivity
analysis (39 parameters); threshold analyses for the scan payment and the hazard ratios; results at 6 months,
2, 5, 10 and 20 years and for starting ages 55–75; probabilistic sensitivity analysis (10,000 iterations);
expected value of perfect information.

**Assumptions to be aware of:**
- csPCa missed by both strategies and cancers arising after the diagnostic phase affect both strategies equally
  and are not modelled.
- Undetected low-grade cancer is diagnosed at 5% per year (the most influential parameter in the one-way analysis) and
  carries no excess metastasis hazard in the base case (the PSMA pathway remains cost-effective up to a hazard ratio
  of 2.07).
- Treatment costs are approximated by one year of all-cause Medicare costs after treatment initiation.
- No disutility for an unresolved suspicion and no benefit from the reassurance of a negative scan.
- Further modelling choices are listed in `docs/model_specification.md`, section 16.

## Main results (base case, per man)

| | Systematic biopsy | PSMA pathway | Difference |
| --- | --- | --- | --- |
| Costs (US$ 2026) | 31,675 | 31,847 | +172 |
| QALYs | 11.411 | 11.477 | +0.066 |
| Life years, undiscounted | 20.639 | 20.622 | −0.017 |

Per 1,000 men, the PSMA pathway avoids 491 first biopsies, 215 low-grade diagnoses and 131 immediate radical
treatments, with 1.6 additional metastases and 1.3 additional prostate cancer deaths. The incremental
cost-effectiveness ratio is about US$2,600 per QALY. The pathway remains cost-effective up to a scan payment of
US$10,625 at US$100,000 per QALY, and in 42 of 45 scenarios. Probabilistic analysis:
mean incremental cost US$286 (95% credible interval −2,738 to 3,486), +0.063 QALYs, probability of
cost-effectiveness 87.7%, 95.7% and 97.4% at US$50,000, 100,000 and 150,000 per QALY.

## Verification

The model is implemented twice, in R and in Python (double programming, based on `docs/model_specification.md`).
This repository contains the R version. It is compared with the results of the Python version, which are stored in
`tests/reference_python/`:

| Stage | Content | Agreement |
| --- | --- | --- |
| A | Decision tree, Markov model, base case | all outputs, relative difference ≤1e-9 |
| B | Scenarios, one-way and two-way analyses, thresholds, horizons, ages, verification checks | all table values, relative difference ≤1e-9 (threshold payments within US$1, the tolerance of the Python root finder) |
| C | Probabilistic sensitivity analysis | identical for each of the 10,000 Python draws, also with the alternative hazard-ratio assumptions; R's own draws agree within Monte Carlo error |
| D | Value of information | EVPI identical; partial EVPI within US$2 per man at US$100,000 per QALY (different GAM software) |

Run the comparison with `Rscript tests/run_tests.R` (about 5 minutes; `--skip-psa` for stages A and B only).
The probabilistic results above use R's own random numbers (seed 20261118, R 4.6.2); `Rscript run_psa.R --python-draws`
repeats the analysis on the Python draws.

## Outputs (`results/`)

`summary_deterministic.json` (base case, cost components, threshold payments, hazard-ratio thresholds, break-even
treatment cost), `base_case_strategies.csv` (absolute results, discounted and undiscounted),
`scenarios.csv`, `dsa.csv`, `twoway_price_detection.csv`, `qaly_decomposition.csv`, `horizons.csv`, `ages.csv`,
`hr_series.csv`, `hr_cs_series.csv`, `three_strategies.csv`; probabilistic analysis `summary_psa.json`,
`psa.csv`, `ceac.csv`, `psa_hr_variants.csv`, `voi.csv`; `figures/` (Fig. 1–4, TIFF at 600 dpi and PDF).

## Changes from version 7.0

Pathology billed once per patient (HCPCS G0416) instead of per specimen; follow-up cost after treatment US$1,540 instead
of US$2,030 per year; urinary retention pooled over three studies (23/2,055); two scenarios added with the previous cost
assumptions. Details: `docs/model_specification.md`, section 18.

## Changes from version 6

Additive instead of multiplicative utility decrements in the base case; all costs in US$ 2026; biopsy complication rates
from ProBE-PC and NORAPP; log-normal distribution with median 1.0 for the hazard ratio of undetected low-grade cancer;
revised scenarios. Details: `docs/model_specification.md`, section 17.

## License

MIT License (see `LICENSE`).
