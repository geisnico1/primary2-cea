# Base case of the R re-implementation. Usage (from the R model folder):  Rscript run_base.R
source("R/params.R")
source("R/model.R")

p0 <- base_params(load_life_table("data/lifetable_us_male_2023.csv"))
r <- compare_strategies(p0)
cat(sprintf("Systematic biopsy : cost US$%10.2f  QALYs %.4f  LY %.4f\n", r$soc$cost, r$soc$qaly, r$soc$ly))
cat(sprintf("PSMA PET/CT path  : cost US$%10.2f  QALYs %.4f  LY %.4f\n", r$pet$cost, r$pet$qaly, r$pet$ly))
cat(sprintf("Incremental       : cost US$%10.2f  QALYs %.4f  NMB(100k) US$%.2f\n", r$d_cost, r$d_qaly, r$nmb100))
cat(sprintf("Per 1,000 men     : metastases %+.1f, prostate cancer deaths %+.1f\n",
            1000 * (r$pet$met - r$soc$met), 1000 * (r$pet$pca_death - r$soc$pca_death)))
