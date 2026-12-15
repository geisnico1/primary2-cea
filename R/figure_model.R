# Figure 1: structure of the model. Panel a: decision tree per 1,000 men; panel b: Markov model.
# All numbers come from decision_tree() and the input values. Coordinates are millimetres on a page 174 mm wide.
FIG1_HEIGHT <- 232

draw_model_figure <- function(p) {
  BLUE <- "#1f4e79"; RED <- "#9c2f2b"; GREY <- "#595959"; GOLD <- "#b8860b"; CREAM <- "#fff8e6"
  GE3 <- "ISUP ≥3"
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", cex = 1, lend = "butt")
  plot(NA, xlim = c(0, 174), ylim = c(0, FIG1_HEIGHT), axes = FALSE, xlab = "", ylab = "")
  txt <- function(x, y, s, h = 0, v = 0.5, col = "black", bold = FALSE)
    text(x, y, s, adj = c(h, v), col = col, font = if (bold) 2 else 1)
  path <- function(x, y, col = GREY, lwd = 1) lines(x, y, col = col, lwd = lwd, ljoin = "mitre")
  entry_mark <- function(x, y) polygon(x + c(-1.1, 1, 1), y + c(0, 1.2, -1.2), col = CREAM, border = GOLD, lwd = 1)
  chance <- function(x, y) points(x, y, pch = 21, bg = "white", col = BLUE, cex = 1.2, lwd = 1.4)
  decision <- function(x, y) points(x, y, pch = 22, bg = BLUE, col = BLUE, cex = 1.4)
  n1000 <- function(x) format(round(1000 * x), big.mark = ",", trim = TRUE)
  pct <- function(x) sprintf("%.0f%%", 100 * x)

  # ---- panel a ----
  soc <- decision_tree(p, "SOC"); pet <- decision_tree(p, "PET")
  x0 <- 37; x1 <- 70; x2 <- 101; x3 <- 125; x4 <- 135; xs <- x4 + 2.5; xn <- 173   # x1: PET node, x2: biopsy node
  top <- FIG1_HEIGHT - 12; dy <- 6.2
  rows_s <- top - dy * 0:5; rows_p <- top - dy * (6:11 + 0.5); rows_n <- top - dy * (12:15 + 1)
  txt(0, FIG1_HEIGHT - 2.5, "a", bold = TRUE)
  txt(x2 + 2, top + 6, "Biopsy result or true status", col = GREY, h = 0.28)
  txt(xs, top + 6, "Markov entry state", col = BLUE); txt(xn, top + 6, "n", h = 1, col = BLUE)
  leaf <- function(y, state, n) {
    entry_mark(x4, y); txt(xs, y, state, col = BLUE); txt(xn, y, n1000(n), h = 1, bold = TRUE)
  }
  detected <- function(tr, r, no_cancer) {                  # biopsy results and management of one biopsy node
    y2 <- mean(r[2:3]); y1 <- mean(r[4:5]); yn <- mean(c(r[1], y2, y1, r[6]))
    path(c(x2, x2), c(r[1], r[6]))
    path(c(x2, x4), c(r[1], r[1])); path(c(x2, x4), c(r[6], r[6]))
    label <- function(y, s, n = NULL) {
      txt(x2 + 1.5, y + 0.8, s, v = 0); if (!is.null(n)) txt(x3 - 1.8, y + 0.8, n1000(n), h = 1, v = 0, bold = TRUE)
    }
    split <- function(y, r2, share) {
      path(c(x2, x3), c(y, y)); path(c(x3, x3), r2); for (k in r2) path(c(x3, x4), c(k, k)); chance(x3, y)
      txt(x3 + 1, r2[1] + 0.7, pct(share), v = 0, col = GREY); txt(x3 + 1, r2[2] + 0.7, pct(1 - share), v = 0, col = GREY)
    }
    split(y2, r[2:3], p$int_p_as); split(y1, r[4:5], p$low_p_as)
    label(r[1], GE3, tr$info$det_high); label(y2, "ISUP 2", tr$info$det_int); label(y1, "ISUP 1", tr$info$det_ins)
    label(r[6], "No cancer")
    leaf(r[1], paste("Treated", GE3), tr$v[["HIGH_TX_1"]])
    leaf(r[2], "Surveillance ISUP 2", tr$v[["INT_AS_1"]]); leaf(r[3], "Treated ISUP 2", tr$v[["INT_TX_1"]])
    leaf(r[4], "Surveillance ISUP 1", tr$v[["LOW_AS_1"]]); leaf(r[5], "Treated ISUP 1", tr$v[["LOW_TX_1"]])
    leaf(r[6], "No cancer", no_cancer)
    yn
  }
  ys <- detected(soc, rows_s, 1 - soc$info$det_cs - soc$info$det_ins)
  yp <- detected(pet, rows_p, pet$info$n_bx - pet$info$det_cs - pet$info$det_ins)
  und <- pet$v[c("HIGH_UND", "INT_UND", "LOW_UND")]; yn <- mean(rows_n)
  path(c(x2, x2), range(rows_n)); for (k in rows_n) path(c(x2, x4), c(k, k))
  names_n <- c(paste0(GE3, ", missed"), "ISUP 2, missed", "ISUP 1, undetected", "No cancer")
  for (k in 1:4) txt(x2 + 1.5, rows_n[k] + 0.8, names_n[k], v = 0)
  leaf(rows_n[1], paste("Missed", GE3), und[[1]]); leaf(rows_n[2], "Missed ISUP 2", und[[2]])
  leaf(rows_n[3], "Undetected ISUP 1", und[[3]]); leaf(rows_n[4], "No cancer", 1 - pet$info$n_bx - sum(und))

  yt <- mean(c(yp, yn)); y0 <- mean(c(ys, yt))
  path(c(x0, x0), c(ys, yt)); path(c(x0, x2), c(ys, ys)); path(c(x0, x1), c(yt, yt)); path(c(x1, x1), c(yp, yn))
  path(c(x1, x2), c(yp, yp)); path(c(x1, x2), c(yn, yn))
  decision(x0, y0); chance(x2, ys); chance(x1, yt); chance(x2, yp); chance(x2, yn)
  lh <- 3.5                                                 # line spacing (mm)
  lines_up <- function(x, y, s, bold = FALSE) for (k in seq_along(s)) txt(x, y + 1 + lh * (length(s) - k), s[k], v = 0, bold = bold)
  txt(x0 - 3, y0 + 2 * lh, "Biopsy-naïve men with", h = 1); txt(x0 - 3, y0 + lh, "PI-RADS 3 or clinically", h = 1)
  txt(x0 - 3, y0, "high-risk PI-RADS 2,", h = 1); txt(x0 - 3, y0 - lh, "age 61 years", h = 1)
  txt(x0 - 3, y0 - 2 * lh, "(1,000 per strategy)", h = 1)
  lines_up(x0 + 2, ys, c("Systematic transperineal", "biopsy in all men"), bold = TRUE)
  text(x0 + 2, yt + 1 + lh, expression(bold("["^"68" * "Ga]Ga-PSMA-11")), adj = c(0, 0))
  lines_up(x0 + 2, yt, "PET/CT in all men", bold = TRUE)
  lines_up(x1 + 2, yp, c("PRIMARY score", "3–5: targeted", "biopsy")); lines_up(x1 + 2, yn, c("PRIMARY score", "1–2: no biopsy,", "PSA follow-up"))
  below <- function(x, y, n) txt(x - 2, y - 1.3, n1000(n), h = 1, v = 1, bold = TRUE)
  below(x2, ys, 1); below(x1, yt, 1); below(x2, yp, pet$info$n_bx); below(x2, yn, 1 - pet$info$n_bx)
  yk <- min(rows_n) - 1
  decision(3, yk); txt(5.5, yk, "decision", col = GREY); chance(22, yk); txt(24.5, yk, "chance node", col = GREY)
  entry_mark(47, yk); txt(49.5, yk, "entry into Markov model", col = GREY)

  # ---- panel b ----
  yb <- min(rows_n) - 8
  txt(0, yb, "b", bold = TRUE)
  h <- 10; u <- c(6, 36); a <- c(50, 82); t <- c(96, 124); m <- c(146, 173)   # left and right edges of the columns
  head_y <- yb - 4; r1 <- yb - 31; r2 <- r1 - 26; r3 <- r2 - 23
  for (k in list(list(u, "No diagnosis"), list(a, "Active surveillance"), list(t, "Radical treatment"), list(m, "Metastases")))
    txt(mean(k[[1]]), head_y, k[[2]], h = 0.5, col = BLUE)
  box_ <- function(e, y, s, tunnel = FALSE, entry = FALSE, fill = "#eef3f8", edge = BLUE, lty = 1, height = h) {
    if (tunnel) rect(e[1] + 1.2, y - height / 2 - 1.2, e[2] + 1.2, y + height / 2 - 1.2, col = "white", border = edge)
    rect(e[1], y - height / 2, e[2], y + height / 2, col = fill, border = edge, lwd = 1.3, lty = lty)
    for (k in seq_along(s)) txt(mean(e), y + lh * ((length(s) + 1) / 2 - k), s[k], h = 0.5)
    if (entry) entry_mark(e[1] - 2.6, y + height / 2 - 1.6)
  }
  arrow <- function(x, y, col = GREY, lwd = 1) {
    k <- length(x); dx <- sign(x[k] - x[k - 1]); dyy <- sign(y[k] - y[k - 1]); L <- 2; W <- 0.85
    path(c(x[-k], x[k] - dx * L * 0.8), c(y[-k], y[k] - dyy * L * 0.8), col, lwd)
    polygon(x[k] - dx * c(0, L, L) + abs(dyy) * c(0, W, -W), y[k] - dyy * c(0, L, L) + abs(dx) * c(0, W, -W), col = col, border = NA)
  }
  for (r in c(r1, r2)) {
    arrow(c(u[2], a[1]), c(r, r)); arrow(c(a[2] + 1.2, t[1]), c(r, r)); arrow(c(t[2] + 1.2, m[1]), c(r, r))
    arrow(c(u[2] - 5, u[2] - 5, mean(t), mean(t)), c(r - h / 2, r - h / 2 - 4.5, r - h / 2 - 4.5, r - h / 2 - 1.2))
    arrow(c(mean(a), mean(a), m[1]), c(r + h / 2, r + h / 2 + 2.8, r + h / 2 + 2.8))
    arrow(c(u[2] - 5, u[2] - 5, m[1]), c(r + h / 2, r + h / 2 + 5.8, r + h / 2 + 5.8), RED, 1.6)
  }
  arrow(c(mean(t) - 8, mean(t) - 8), c(r2 - h / 2 - 4.5, r3 + h / 2)); txt(mean(t) - 6, r3 + h / 2 + 4, "upgraded", col = GREY)
  arrow(c(u[2], t[1]), c(r3, r3)); arrow(c(t[2] + 1.2, m[1]), c(r3, r3))
  arrow(c(u[2] - 5, u[2] - 5, m[1]), c(r3 - h / 2, r3 - h / 2 - 3.8, r3 - h / 2 - 3.8), RED, 1.6)
  box_(u, r1 + 18, "No cancer", entry = TRUE, fill = "#f7f7f7", edge = GREY, height = 8)
  box_(u, r1, c("Undetected", "ISUP 1"), entry = TRUE); box_(u, r2, c("Missed", "ISUP 2"), entry = TRUE)
  box_(u, r3, c("Missed", GE3), entry = TRUE)
  box_(a, r1, c("Surveillance", "ISUP 1"), TRUE, TRUE); box_(a, r2, c("Surveillance", "ISUP 2"), TRUE, TRUE)
  box_(t, r1, c("Treated", "ISUP 1"), TRUE, TRUE); box_(t, r2, c("Treated", "ISUP 2"), TRUE, TRUE)
  box_(t, r3, c("Treated", GE3), TRUE, TRUE)
  m_top <- r1 + h / 2 + 8.5; m_bot <- r3 - h / 2 - 6
  box_(m, (m_top + m_bot) / 2, c("Metastatic", "disease"), fill = CREAM, edge = GOLD, height = m_top - m_bot)
  yd <- m_bot - 11
  arrow(c(mean(m), mean(m)), c(m_bot, yd + h / 2))
  box_(m, yd, c("Prostate", "cancer death"), fill = "#f2dcdb", edge = RED)
  box_(c(88, 130), yd, c("Death from other causes", "(from every living state)"), fill = "#f7f7f7", edge = GREY, lty = 2)
  entry_mark(4, yd + 2); txt(6.5, yd + 2, "entry from the decision tree (a)", col = GREY)
  path(c(2.6, 5.4), c(yd - 3, yd - 3), RED, 1.6); txt(6.5, yd - 3, "metastasis while undetected or missed", col = RED)
  stopifnot(yd - h / 2 > 0.3)                              # everything fits on the page
}
