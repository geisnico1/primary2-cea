# Figures 1-4 of the manuscript, 174 mm wide, lettering 8 pt -> results/figures/
# Each figure is written as TIFF (600 dpi) and as PDF (vector graphics, fonts embedded).
# Usage (from the R model folder, after run_analyses.R and run_psa.R):  Rscript run_figures.R
for (f in c("params.R", "model.R", "scenarios.R", "analyses.R", "figure_model.R")) source(file.path("R", f), encoding = "UTF-8")
p0 <- base_params(load_life_table("data/lifetable_us_male_2023.csv"))
base <- compare_strategies(p0)
dir.create(file.path("results", "figures"), recursive = TRUE, showWarnings = FALSE)

BLUE <- "#1f4e79"; RED <- "#c0504d"; GREY <- "#595959"
MINUS <- "−"; DASH <- "–"; GE <- "≥"
num <- function(x) sub("-", MINUS, format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE), fixed = TRUE)
num <- Vectorize(num, USE.NAMES = FALSE)

figure <- function(name, height_mm, draw) {
  mac <- Sys.info()[["sysname"]] == "Darwin"                # the quartz device cannot compress; done with sips below
  path <- file.path("results", "figures", paste0(name, c(".tif", ".pdf")))
  page <- function() {
    par(las = 1, bty = "l", tcl = -0.25, mgp = c(2.2, 0.5, 0), cex = 1)
    draw()
    grDevices::dev.off()
  }
  grDevices::tiff(path[1], width = 174, height = height_mm, units = "mm", res = 600, pointsize = 8,
                  compression = if (mac) "none" else "lzw", type = if (mac) "quartz" else "cairo", family = "Helvetica")
  page()
  if (mac) system2("sips", c("-s dpiWidth 600 -s dpiHeight 600 -s format tiff -s formatOptions lzw", path[1], "--out", path[1]),
                   stdout = FALSE)
  if (mac) grDevices::quartz(type = "pdf", file = path[2], width = 174 / 25.4, height = height_mm / 25.4, pointsize = 8,
                             family = "Helvetica")
  else grDevices::cairo_pdf(path[2], width = 174 / 25.4, height = height_mm / 25.4, pointsize = 8, family = "Helvetica")
  page()
}

# ---- Fig. 1: structure of the model ----
figure("Fig1_model", FIG1_HEIGHT, function() draw_model_figure(p0))

# ---- Fig. 2: cost-effectiveness plane and acceptability curve (R's own draws) ----
figure("Fig2_psa", 90, function() {
  psa <- utils::read.csv("results/psa.csv"); ceac <- utils::read.csv("results/ceac.csv")
  par(mfrow = c(1, 2), mar = c(3.4, 4.4, 1.8, 1.2), cex = 1)
  plot(NA, xlim = range(psa$d_qaly, -0.03), ylim = c(min(psa$d_cost) - 0.35 * diff(range(psa$d_cost)), max(psa$d_cost)), axes = FALSE, xlab = "Incremental QALYs", ylab = "")
  points(psa$d_qaly, psa$d_cost, pch = 16, cex = 0.25, col = grDevices::adjustcolor(BLUE, 0.25))
  ax <- pretty(par("usr")[1:2]); axis(1, ax, sub("-", MINUS, format(ax, nsmall = 2, trim = TRUE)))
  ay <- pretty(par("usr")[3:4]); axis(2, ay, num(ay)); box()
  title(ylab = "Incremental cost (US$)", mgp = c(3.4, 0.5, 0))
  abline(h = 0, v = 0, lwd = 0.7)
  for (i in 1:3) abline(0, WTP_LIST[i], col = GREY, lty = c(4, 2, 3)[i])
  points(mean(psa$d_qaly), mean(psa$d_cost), pch = 21, bg = RED, col = "white", cex = 1.3)
  legend("bottomright", c("mean", paste0("US$", num(WTP_LIST), "/QALY")), pch = c(21, NA, NA, NA), pt.bg = RED,
         col = c("white", rep(GREY, 3)), lty = c(NA, 4, 2, 3), bty = "n", seg.len = 2.6, inset = c(0, 0.01))
  mtext("a", side = 3, adj = 0, line = 0.5, font = 2)
  plot(ceac$wtp / 1000, ceac$p_pet_ce, type = "l", lwd = 2, col = BLUE, ylim = c(0, 1), xaxs = "i", yaxs = "i",
       xlab = "Willingness to pay (US$ thousand per QALY)", ylab = "Probability cost-effective")
  lines(ceac$wtp / 1000, 1 - ceac$p_pet_ce, lwd = 2, col = RED, lty = 2)
  legend("right", c("PSMA PET/CT pathway", "Systematic biopsy"), col = c(BLUE, RED), lty = 1:2, lwd = 2, bty = "n",
         seg.len = 3)
  mtext("b", side = 3, adj = 0, line = 0.5, font = 2)
})

# ---- Fig. 3: tornado diagram, 12 most influential parameters ----
LABELS <- c(
  c_pet = "PSMA PET/CT payment", c_biopsy_sys = "Systematic biopsy episode cost",
  c_biopsy_tgt = "PSMA-arm biopsy episode cost", pet_p_cs = "csPCa detected, PSMA pathway",
  soc_p_cs = "csPCa detected, systematic biopsy", pet_p_ins = "Low-grade cancer detected, PSMA pathway",
  soc_p_ins = "Low-grade cancer detected, systematic biopsy", pet_p_biopsy = "Biopsy rate after PSMA PET/CT",
  p_det_und_cs = "Annual diagnosis of missed csPCa", hr_und_cs = "HR metastasis, missed csPCa",
  r_met_int = "Metastasis risk, treated ISUP 2", r_met_high = paste("Metastasis risk, treated ISUP", paste0(GE, "3")),
  r_met_low = "Metastasis risk, low-grade cancer", hr_und_low = "HR metastasis, undetected low-grade cancer",
  p_det_und_low = "Annual diagnosis of undetected low-grade cancer", du_as = "Utility decrement, active surveillance",
  dur_as = "Duration of surveillance decrement (years)", du_tx_longterm = "Post-recovery utility decrement",
  dur_post = "Duration of post-recovery decrement (years)", du_tx_year1_rp = "First-year decrement, prostatectomy",
  du_diag = "QALY loss per cancer diagnosis", du_biopsy = "QALY loss per biopsy", u_met = "Utility, metastatic disease",
  low_p_as = "Active surveillance share, low-grade cancer", int_p_as = "Active surveillance share, ISUP 2",
  c_met_year = "Annual cost, metastatic disease", c_as_year = "Annual cost, active surveillance",
  c_rp = "Prostatectomy episode cost", c_rt = "Radiotherapy episode cost",
  c_fu_year = "Annual follow-up cost after treatment", p_infect_hosp = "Biopsy infection with hospitalisation",
  c_infect_hosp = "Cost of infection hospitalisation", r_death_met = "Survival with metastatic disease",
  discount = "Discount rate (costs and QALYs)", p_upgrade_late = "Upgrading of late-diagnosed missed ISUP 2",
  p_rebx_neg = "Negative repeat biopsy of PET-negative men", p_as_to_tx = "Annual conversion from surveillance to treatment",
  p_retention = "Urinary retention after biopsy", bx_per_late_diag = "Biopsies per later diagnosis")
stopifnot(setequal(names(LABELS), names(DSA_RANGES)))

fmt_value <- function(param, v) {
  if (startsWith(param, "r_met")) return(sprintf("%.0f%% at 15 y", 100 * (1 - exp(-15 * v))))
  if (param == "r_death_met") return(sprintf("median %.1f y", log(2) / v))
  if (startsWith(param, "c_")) return(paste0("US$", num(v)))
  format(signif(v, 3), trim = TRUE)
}
figure("Fig3_tornado", 118, function() {
  d <- utils::read.csv("results/dsa.csv")[12:1, ]
  lab <- mapply(function(p, l, h) paste0(LABELS[[p]], "\n", fmt_value(p, l), " to ", fmt_value(p, h)), d$param, d$lo, d$hi)
  par(mar = c(3.8, 20, 0.8, 1.2))
  r <- range(d$nmb_lo, d$nmb_hi, 0)
  plot(NA, xlim = r + c(-0.03, 0.03) * diff(r), ylim = c(0.5, 12.5), axes = FALSE, yaxs = "i", ylab = "",
       xlab = "Incremental net monetary benefit (US$ per man, at US$100,000 per QALY)")
  abline(v = 0, col = GREY, lty = 2)
  y <- 1:12
  rect(base$nmb100, y - 0.32, d$nmb_lo, y + 0.32, col = BLUE, border = NA)
  rect(base$nmb100, y - 0.32, d$nmb_hi, y + 0.32, col = RED, border = NA)
  abline(v = base$nmb100, lwd = 1.2)
  at <- pretty(r); axis(1, at, num(at)); axis(2, y, lab, tick = FALSE)
  legend("bottomright", c("lower input value", "upper input value"), fill = c(BLUE, RED), border = NA, bty = "n")
})

# ---- Fig. 4: net monetary benefit by scan payment ----
figure("Fig4_threshold", 122, function() {
  cases <- list(
    list("Base case", list(), 1, BLUE),
    list("No excess hazard for missed csPCa (HR 1.0)", list(hr_und_int = 1, hr_und_high = 1), 2, BLUE),
    list("Lifelong surveillance and post-recovery decrements", list(late_keep = TRUE), 3, BLUE),
    list("Pooled PIVOT HR 1.59 also for undetected low-grade cancer", list(hr_und_low = 1 / 0.63), 2, RED),
    list("HRs as in Privé et al. (1.85 / 2.38 / 2.70)", list(hr_und_low = 1.85, hr_und_int = 2.38, hr_und_high = 2.70), 4, RED))
  price <- c(0, 18000)                                     # incremental cost is linear in the payment
  nmb <- sapply(cases, function(k) sapply(price, function(x)
    compare_strategies(do.call(modify, c(list(p0, c_pet = x), k[[2]])))$nmb100)) / 1000
  par(mar = c(10, 4.6, 0.8, 1.2))
  plot(NA, xlim = price, ylim = range(nmb), xaxs = "i", axes = FALSE,
       xlab = "Payment per PSMA PET/CT (US$; facility, professional component and radiopharmaceutical)",
       ylab = "Incremental net monetary benefit\n(US$ thousand per man, at US$100,000 per QALY)")
  at <- pretty(price); at <- at[at <= price[2]]; axis(1, at, num(at)); ay <- pretty(range(nmb)); axis(2, ay, num(ay)); box()
  abline(h = 0, lwd = 0.8); abline(v = p0$c_pet, col = GREY)
  text(p0$c_pet, min(nmb), sprintf("base-case Medicare\npayment (US$%s)", num(p0$c_pet)), pos = 4, col = GREY, offset = 0.3)
  for (i in seq_along(cases)) lines(price, nmb[, i], lty = cases[[i]][[3]], col = cases[[i]][[4]], lwd = 1.8)
  legend("bottom", sapply(cases, `[[`, 1), lty = sapply(cases, `[[`, 3), col = sapply(cases, `[[`, 4), lwd = 1.8,
         bty = "n", seg.len = 3.5, inset = c(0, -0.38), xpd = TRUE)
})
cat("Figures written to results/figures/\n")
