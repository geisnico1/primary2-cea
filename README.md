# PSMA PET/CT-directed biopsy versus systematic biopsy: cost-effectiveness analysis (PRIMARY2)

Model-based cost-utility analysis of [68Ga]Ga-PSMA-11 PET/CT-directed biopsy compared with systematic
transperineal biopsy in biopsy-naive men with suspected prostate cancer, based on the randomised PRIMARY2 trial
(Buteau et al., Lancet Oncol 2026;27:839–48). US healthcare sector perspective with Medicare payments.

> **Status:** model version 6 (10 November 2026), accompanying a manuscript in preparation for the *European
> Journal of Nuclear Medicine and Molecular Imaging*. Citation details will be added on publication. Reporting
> follows CHEERS 2022.

## Running the model

Open `primary2-cea.Rproj` in RStudio and source `run_all.R`, or from a terminal in this folder:

```
Rscript run_all.R
```

The model and the probabilistic analysis need base R only (developed and tested with R 4.6.2). The value-of-information analysis needs
`mgcv`, the result files `jsonlite`, the tests `testthat`. Results are written to `results/`. The complete run
takes about 8 minutes; the base case alone (`Rscript run_base.R`) takes a second.

## Structure

| File | Content |
| --- | --- |
| `R/params.R` | All base-case inputs, derived PET/CT and biopsy costs (sources in `docs/model_specification.md`, section 3) |
| `R/model.R` | Decision tree (diagnostic phase) and lifetime Markov cohort model; comparison of the two strategies |
| `R/scenarios.R` | The 42 scenarios and the ranges of the one-way sensitivity analysis |
| `R/analyses.R` | Threshold scan payment, QALY decomposition, one-way and two-way analyses, hazard-ratio analyses, time horizons, starting ages, hypothetical comparator strategies, verification checks |
| `R/psa.R` | Probabilistic sensitivity analysis (distributions, sampling, summary, acceptability curve) |
| `R/voi.R` | Expected value of perfect information, overall and by parameter group (GAM metamodel) |
| `R/reference.R` | Locates the reference results of the original implementation for the tests |
| `data/lifetable_us_male_2023.csv` | US life table 2023, males (NCHS) |
| `run_base.R`, `run_analyses.R`, `run_psa.R`, `run_voi.R` | Individual analyses; `run_all.R` runs all of them |
| `tests/` | Comparison with the original implementation (see «Verification») |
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

**Perspective, horizon, discounting:** US healthcare sector, Medicare national payment rates; lifetime; 3% per
year for costs and QALYs.

**Outcomes:** discounted costs, QALYs and life years per man; events per 1,000 men; incremental
cost-effectiveness ratio; net monetary benefit at US$50,000, 100,000 and 150,000 per QALY.

**Key inputs:**
- PRIMARY2: csPCa 51/294 (systematic) vs 39/324 (PSMA pathway); low-grade cancer 105/294 vs 46/324;
  165/324 biopsied in the PSMA pathway.
- PSMA PET/CT US$4,181: facility payment (APC 5594) US$1,460.92, professional component US$109.56,
  radiopharmaceutical US$2,610.48 (mean of [68Ga]Ga-gozetotide and [18F]piflufolastat); range across agents
  US$3,383–7,443.
- Missed csPCa: metastasis hazard ratio 1.59 while undetected (PIVOT), diagnosed at 25% per year.
  Undetected low-grade cancer: no excess hazard, diagnosed at 5% per year.
- Utility decrements and durations from the ERSPC quality-of-life analysis (Heijnsdijk et al. 2012), applied
  multiplicatively to age-specific norms.

**Analyses:** base case; 42 scenarios including a pessimistic and an optimistic composite; one-way sensitivity
analysis (39 parameters); threshold analyses for the scan payment and the hazard ratios; results at 6 months,
2, 5, 10 and 20 years and for starting ages 55–75; probabilistic sensitivity analysis (10,000 iterations);
expected value of perfect information.

**Assumptions to be aware of:**
- csPCa missed by both strategies and cancers arising after the diagnostic phase affect both strategies equally
  and are not modelled.
- Undetected low-grade cancer carries no excess metastasis hazard in the base case; this is the most
  influential assumption (the PSMA pathway remains cost-effective up to a hazard ratio of 1.95).
- Treatment costs are approximated by one year of all-cause Medicare costs after treatment initiation.
- No disutility for an unresolved suspicion and no benefit from the reassurance of a negative scan.
- Further modelling choices are listed in `docs/model_specification.md`, section 16.

## Main results (base case, per man)

| | Systematic biopsy | PSMA pathway | Difference |
| --- | --- | --- | --- |
| Costs (US$) | 33,086 | 32,704 | −382 |
| QALYs | 11.466 | 11.519 | +0.053 |

Per 1,000 men, the PSMA pathway avoids 491 first biopsies, 215 low-grade diagnoses and 131 immediate radical
treatments, with 1.6 additional metastases and 1.3 additional prostate cancer deaths. It remains cost-effective
up to a scan payment of US$9,872 at US$100,000 per QALY, and in 38 of 42 scenarios. Probabilistic analysis:
mean incremental cost US$148 (95% credible interval −2,769 to 3,113), +0.043 QALYs, probability of
cost-effectiveness 83.5%, 92.5% and 95.6% at US$50,000, 100,000 and 150,000 per QALY.

## Verification

The model was first implemented in Python. This R version was written independently from
`docs/model_specification.md` (double programming) and is compared with the results of the original
implementation, which are stored in `tests/reference_python_v6/`:

| Stage | Content | Agreement |
| --- | --- | --- |
| A | Decision tree, Markov model, base case | all outputs, largest relative difference 3e-14 |
| B | Scenarios, one-way and two-way analyses, thresholds, horizons, ages, verification checks | 2,614 values, ≤1e-10 |
| C | Probabilistic sensitivity analysis | identical for each of the 10,000 draws of the original model; R's own draws agree within Monte Carlo error |
| D | Value of information | EVPI identical; partial EVPI within US$1.2 per man (different GAM software) |

Run the comparison with `Rscript tests/run_tests.R` (about 3.5 minutes; `--skip-psa` for stages A and B only).
`Rscript run_psa.R --python-draws` reproduces the probabilistic results reported above exactly; the default
`run_psa.R` uses R's own random numbers (seed 20261118).

## Outputs (`results/`)

`summary_deterministic.json` (base case, cost components, threshold payments, hazard-ratio thresholds),
`scenarios.csv`, `dsa.csv`, `twoway_price_detection.csv`, `qaly_decomposition.csv`, `horizons.csv`, `ages.csv`,
`hr_series.csv`, `hr_cs_series.csv`, `three_strategies.csv`; probabilistic analysis `summary_psa.json`,
`psa.csv`, `ceac.csv`, `voi.csv` (R draws) and `summary_psa_python_draws.json`, `psa_python_draws.csv`,
`ceac_python_draws.csv`, `voi_python_draws.csv` (draws of the original model).

## License

MIT License (see `LICENSE`).
