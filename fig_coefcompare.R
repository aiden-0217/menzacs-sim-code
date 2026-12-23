## fig_coefcompare.R -- Figure 3.2 of the dissertation: component coefficients
## re-derived after fading against those re-derived without fading, under
## uniform fading (left) and differential fading (right).
## Self-contained: seed 2026, so the figure is reproduced exactly.
## usage: Rscript fig_coefcompare.R   (writes figures/coef-compare.pdf)

source("sim_functions.R")
res    <- readRDS("results/combined.rds")
H0_ref <- res$H0_ref

set.seed(2026)
f_fresh_u <- derive_new_score(lambda = 0.8, gamma_after = 1,   delta = 0.18)
f_drift_u <- derive_new_score(lambda = 0.8, gamma_after = 0.5, delta = 0.18)
f_fresh_d <- derive_new_score_differential(lambda = 0.8, decay_after = 1,   delta = 0.18)
f_drift_d <- derive_new_score_differential(lambda = 0.8, decay_after = 0.5, delta = 0.18)

x_uniform      <- coef(f_fresh_u);  y_uniform      <- coef(f_drift_u)
x_differential <- coef(f_fresh_d);  y_differential <- coef(f_drift_d)
stopifnot(identical(names(x_uniform), names(y_uniform)),
          identical(names(x_differential), names(y_differential)),
          identical(names(x_uniform), names(x_differential)))

decaying_vars <- c("tchdl", "sbp", "hrate", "egfr", "hb", "killip", "ef")
all_vars <- c("age","male","nzdep","prior_cvd","prior_hf","copd","diab","af",
              "smoke","arrest","tchdl","sbp","acs","hrate","egfr","hb",
              "killip","ef","cad","pci")
var_of <- sapply(names(x_uniform), function(n) {
  hits <- all_vars[startsWith(n, all_vars)]
  hits[which.max(nchar(hits))]
})
measurement_component <- var_of %in% decaying_vars
stopifnot(sum(measurement_component) == 23)

point_colour <- ifelse(measurement_component, adjustcolor("steelblue", 0.55), "grey30")
point_size   <- ifelse(measurement_component, 1.25, 1)
point_symbol <- ifelse(measurement_component, 19, 1)

axis_limit    <- 1.05 * max(abs(c(x_uniform, y_uniform, x_differential, y_differential)))
common_limits <- c(-axis_limit, axis_limit)

draw_weight_plot <- function(x, y, title, show_legend = FALSE) {
  plot(x, y, type = "n", xlim = common_limits, ylim = common_limits, asp = 1,
       main = title,
       xlab = "Estimated coefficient, no fading",
       ylab = "Estimated coefficient, after fading")
  abline(h = 0, v = 0, col = "grey85")
  abline(a = 0, b = 1, lty = 2, lwd = 1.5)
  abline(lm(y ~ 0 + x), col = "red", lwd = 2)
  points(x, y, pch = point_symbol, col = point_colour, cex = point_size)
  if (show_legend)
    legend("topleft", legend = c("Admission measurements", "Other score components"),
           pch = c(19, 1), col = c("steelblue", "grey30"), bty = "n", cex = 0.85)
}

dir.create("figures", showWarnings = FALSE)
pdf("figures/coef-compare.pdf", width = 8, height = 4.3)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
draw_weight_plot(x_uniform,      y_uniform,      "Uniform fading")
draw_weight_plot(x_differential, y_differential, "Differential fading", show_legend = TRUE)
par(op)
dev.off()

cat("slope, uniform panel:     ",
    round(coef(lm(y_uniform ~ 0 + x_uniform)), 3), "\n")
cat("slope, differential panel:",
    round(coef(lm(y_differential ~ 0 + x_differential)), 3), "\n")
cat("wrote figures/coef-compare.pdf\n")
