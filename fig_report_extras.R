## fig_report_extras.R -- Figure 3.1 of the dissertation: the estimated
## strength of the score over follow-up when it halves after year one.
##   writes figures/zph-illustration.pdf
## usage: Rscript fig_report_extras.R

source("sim_functions.R")
res    <- readRDS("results/combined.rds")
H0_ref <- res$H0_ref
dir.create("figures", showWarnings = FALSE)

set.seed(790)
big_cohort <- simulate_cohort(20000)
big_pi     <- prognostic_index(big_cohort)
big_surv   <- simulate_nph(big_pi, 0.5 * big_pi, H0_ref)
fit_big    <- coxph(Surv(time, event) ~ pi,
                    data = cbind(big_surv, pi = big_pi), model = TRUE)
zp <- cox.zph(fit_big)

pdf("figures/zph-illustration.pdf", width = 7, height = 4.5)
plot(zp[1], resid = FALSE, lwd = 2,
     xlab = "Years of follow-up", ylab = "Strength of the score over time")
abline(h = c(1, 0.5), lty = 3, col = "grey50")
dev.off()

cat("wrote figures/zph-illustration.pdf\n")
