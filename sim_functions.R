## sim_functions.R -- all function definitions and constants for the MENZACS
## simulation. No top-level computation happens here: sourcing this file is
## cheap and side-effect free.

library(survival)

## ============ Table 1: hazard ratios -> log-hazard coefficients ============
HR <- list(
  male          = 1.09,   # as printed in published Table 1 (see the note on
                          # this value in Chapter 2 of the dissertation)
  age           = 1.01,   # per year
  nzdep         = 1.03,   # per quintile
  prior_cvd     = 1.39,
  prior_hf      = 1.36,   # prior heart failure
  copd          = 1.17,
  diabetes      = 1.20,
  af            = 1.20,   # atrial fibrillation
  smoker        = 1.26,
  arrest        = 0.77,   # cardiac arrest at admission

  ## categorical (first level = reference = 1)
  tchdl  = c(`<3` = 1, `3-3.9` = 1.03, `4-4.9` = 1.00, `>=5` = 1.08, missing = 1.09),
  sbp    = c(`120-139` = 1, `<100` = 1.06, `100-119` = 1.13, `140-159` = 1.05,
             `>=160` = 1.05, missing = 1.04),
  acs    = c(UA = 1, NSTEMI = 0.99, STEMI = 1.10),
  hrate  = c(`60-79` = 1, `<60` = 0.95, `>=80` = 1.12, missing = 1.16),
  egfr   = c(`>=90` = 1, `60-89` = 1.02, `30-59` = 1.17, `<30` = 1.53, missing = 1.49),
  hb     = c(not_low = 1, low = 1.22, missing = 1.10),
  killip = c(I = 1, `II-IV` = 1.27, missing = 1.10),
  ef     = c(normal = 1, mild = 1.20, reduced = 1.53, missing = 1.13),
  ## cad single: published Table 1 gives 1.63; 1.68 was transcribed here and
  ## kept. The coefficients define the simulated world, so this does not
  ## affect the conclusions (see Chapter 2 of the dissertation).
  cad    = c(none = 1, single = 1.68, double = 2.05, triple_lms = 2.77,
             unavailable = 2.53),
  pci    = c(none = 1, pci_only = 0.66, cabg = 0.38)
)

BETA <- lapply(HR, log)

## ============ Table 2: cohort composition ============
## (the two EF entries at the end use counts supplied by the study investigators)
P <- list(
  n          = 2015,
  age_mean   = 61,   age_sd = 11,                       # 61 (11)
  male       = 1589 / 2015,                             # 79%
  nzdep      = c(479, 416, 361, 374, 385) / 2015,       # quintiles 1..5
  copd       = 126  / 1984,                             # 6%
  diabetes   = 369  / 1986,                             # 19%
  smoker     = 526  / 2014,                             # 26%
  tchdl_mean = 4.7, tchdl_sd = 1.7, tchdl_miss = 1 - 1872 / 2015, # total:HDL cholesterol ratio
  egfr_med   = 79,  egfr_iqr = c(67, 92), egfr_miss = 1 - 1991 / 2015, # eGFR
  acs        = c(UA = 105, NSTEMI = 1083, STEMI = 827) / 2015,
  ## coronary anatomy: no significant CAD / single / double / triple vessel or left main stem
  cad        = c(none = 86, single = 823, double = 460, triple_lms = 603) / 1972,
  cad_unavail = 1 - 1972 / 2015,                        # no coronary angiography
  pci        = c(pci_only = 1391, cabg = 373) / 1981,   # inpatient revascularisation; remainder = none
  ef_miss    = 203 / 2015,                              # EF missing or not assessed (supplied)
  ef_lt50    = 696 / 1812                               # EF<50% among those assessed (696 from Table 2; denominator supplied)
)

## Observed counts for the MENZACS cohort, n = 2015 (supplied by the study investigators)
SUPPLIED <- list(
  prior_cvd  = 276/2015,   # 13.7%
  prior_hf   = 31/2015,    # 1.5%
  af         = 172/2015,   # 8.5%
  arrest     = 71/2015,    # 3.5%
  sbp        = c(`120-139` = 598, `<100` = 61, `100-119` = 249,
                 `140-159` = 562, `>=160` = 519, missing = 26) / 2015,
  hrate      = c(`60-79` = 945, `<60` = 297, `>=80` = 747, missing = 26) / 2015,
  hb         = c(not_low = 1738, low = 131, missing = 146) / 2015,  # low: <130 men, <115 women
  killip     = c(I = 1802, `II-IV` = 169, missing = 44) / 2015,
  ef_mild_share = 407/696  # 58.5% of EF<50% are "mildly reduced"
)

## ============ Cohort simulation ============
# turn a reported percentage into individual category labels
rcat <- function(n, probs) {
  factor(sample(names(probs), n, replace = TRUE, prob = probs),
         levels = names(probs))
}

# bin a continuous value into the categories the score uses
cut_lab <- function(x, breaks, labels) {
  factor(labels[findInterval(x, breaks)], levels = labels)
}

# create the "missing" category at the observed rate
make_missing <- function(f, rate) {
  stopifnot("missing" %in% levels(f))
  f[runif(length(f)) < rate] <- "missing"
  f
}

simulate_cohort <- function(n = P$n) {

  ## -- directly from Table 2
  age   <- pmax(18, rnorm(n, P$age_mean, P$age_sd))
  male  <- rbinom(n, 1, P$male)
  nzdep <- sample(1:5, n, replace = TRUE, prob = P$nzdep)
  copd  <- rbinom(n, 1, P$copd)
  diab  <- rbinom(n, 1, P$diabetes)
  smoke <- rbinom(n, 1, P$smoker)

  ## TC:HDL is a right-skewed ratio -> lognormal matched to mean/SD
  sdlog  <- sqrt(log(1 + (P$tchdl_sd / P$tchdl_mean)^2))
  tc_raw <- rlnorm(n, log(P$tchdl_mean) - sdlog^2 / 2, sdlog)
  tchdl  <- cut_lab(tc_raw, c(-Inf, 3, 4, 5), c("<3", "3-3.9", "4-4.9", ">=5"))
  tchdl  <- factor(tchdl, levels = names(HR$tchdl))
  tchdl  <- make_missing(tchdl, P$tchdl_miss)

  ## eGFR: normal matched to median and IQR
  eg_sd  <- diff(P$egfr_iqr) / (2 * qnorm(0.75))
  eg_raw <- pmax(5, rnorm(n, P$egfr_med, eg_sd))
  egfr   <- cut_lab(eg_raw, c(-Inf, 30, 60, 90), c("<30", "30-59", "60-89", ">=90"))
  egfr   <- factor(egfr, levels = names(HR$egfr))
  egfr   <- make_missing(egfr, P$egfr_miss)

  acs <- rcat(n, P$acs[names(HR$acs)])

  cad <- rcat(n, c(P$cad * (1 - P$cad_unavail), unavailable = P$cad_unavail))
  cad <- factor(cad, levels = names(HR$cad))

  pci <- rcat(n, c(none = 1 - sum(P$pci), P$pci))
  pci <- factor(pci, levels = names(HR$pci))

  ## EF: ~10% missing; of those assessed, 38% are <50%, split mild/reduced
  p_mild    <- (1 - P$ef_miss) * P$ef_lt50 * SUPPLIED$ef_mild_share
  p_reduced <- (1 - P$ef_miss) * P$ef_lt50 * (1 - SUPPLIED$ef_mild_share)
  ef <- rcat(n, c(normal = 1 - P$ef_miss - p_mild - p_reduced,
                  mild = p_mild, reduced = p_reduced, missing = P$ef_miss))
  ef <- factor(ef, levels = names(HR$ef))

  ## -- supplied by the study investigators (not in Table 2)
  prior_cvd <- rbinom(n, 1, SUPPLIED$prior_cvd)
  prior_hf  <- rbinom(n, 1, SUPPLIED$prior_hf)
  af        <- rbinom(n, 1, SUPPLIED$af)
  arrest    <- rbinom(n, 1, SUPPLIED$arrest)
  sbp       <- factor(rcat(n, SUPPLIED$sbp),    levels = names(HR$sbp))
  hrate     <- factor(rcat(n, SUPPLIED$hrate),  levels = names(HR$hrate))
  hb        <- factor(rcat(n, SUPPLIED$hb),     levels = names(HR$hb))
  killip    <- factor(rcat(n, SUPPLIED$killip), levels = names(HR$killip))

  data.frame(age, male, nzdep, prior_cvd, prior_hf, copd, diab, af, smoke,
             arrest, tchdl, sbp, acs, hrate, egfr, hb, killip, ef, cad, pci)
}

## ============ Clinical summary score ============
prognostic_index <- function(d) {
  lp <- BETA$age * d$age +
        BETA$male * d$male +
        BETA$nzdep * d$nzdep +
        BETA$prior_cvd * d$prior_cvd +
        BETA$prior_hf * d$prior_hf +
        BETA$copd * d$copd +
        BETA$diabetes * d$diab +
        BETA$af * d$af +
        BETA$smoker * d$smoke +
        BETA$arrest * d$arrest +
        BETA$tchdl[d$tchdl] + BETA$sbp[d$sbp] + BETA$acs[d$acs] +
        BETA$hrate[d$hrate] + BETA$egfr[d$egfr] + BETA$hb[d$hb] +
        BETA$killip[d$killip] + BETA$ef[d$ef] + BETA$cad[d$cad] +
        BETA$pci[d$pci]
  as.numeric(lp) - mean(as.numeric(lp))   # "centred on the mean prognostic index"
}

## ============ Baseline hazard ============
## ASSUMPTION: the paper's "416 (20.8%) over a median of 3.5 years" is read here
## as the 3.5-year cumulative incidence. If it is in fact the crude proportion of
## patients with an event under censoring, h0 is about 9% lower
## (0.0611 vs 0.0556). Chapter 4 of the dissertation checks this reading
## against the study data and supports it.
solve_h0 <- function(pi_score, t_star = 3.5, target = 0.208) {
  f <- function(h0) mean(1 - exp(-h0 * exp(pi_score) * t_star)) - target
  uniroot(f, c(1e-8, 5), tol = 1e-12)$root
}

## ============ Survival + censoring ============
simulate_followup <- function(pi_score, h0, admin = c(1.8, 6.0)) {
  n     <- length(pi_score)
  Tsurv <- rexp(n, rate = h0 * exp(pi_score))    # true event time, never fully observed
  Ccens <- runif(n, admin[1], admin[2])    # administrative censoring time
  data.frame(time  = pmin(Tsurv, Ccens),
             event = as.integer(Tsurv <= Ccens),
             Tsurv = Tsurv, Ccens = Ccens)
}

## ============ Model formula ============
RHS  <- paste("age + male + nzdep + prior_cvd + prior_hf + copd + diab + af +",
              "smoke + arrest + tchdl + sbp + acs + hrate + egfr + hb +",
              "killip + ef + cad + pci")
FORM <- as.formula(paste("Surv(time, event) ~", RHS))

## ============ Non-proportional hazards: two-period generator ============
simulate_nph <- function(pi_before, pi_after, h0, t_switch = 1, horizon = 5) {
  n        <- length(pi_before)
  T_before <- rexp(n, rate = h0 * exp(pi_before))
  T_after  <- rexp(n, rate = h0 * exp(pi_after))
  Tsurv    <- ifelse(T_before <= t_switch, T_before, t_switch + T_after)
  data.frame(time  = pmin(Tsurv, horizon),
             event = as.integer(Tsurv <= horizon))
}

## ============ Section 6: uniform drift ============
## x: not in the score, correlated with it (lambda), true effect delta on the outcome
simulate_x <- function(pi_score, lambda, sd_x = 1) {
  lambda * pi_score + rnorm(length(pi_score), 0, sd_x)
}

## Re-derive the score as in the original derivation: independent cohort from
## the same drifted world; x exists there and affects the outcome, but is NOT in the
## derivation model -- as in reality.
derive_new_score <- function(lambda, gamma_after, delta, n_derive = 2e4) {
  train_cohort <- simulate_cohort(n_derive)
  train_pi     <- prognostic_index(train_cohort)
  train_x      <- simulate_x(train_pi, lambda)
  train_surv   <- simulate_nph(train_pi + delta * train_x,
                               gamma_after * train_pi + delta * train_x, H0_ref)
  suppressWarnings(coxph(FORM, data = cbind(train_cohort, train_surv)))
}

one_rep <- function(lambda, gamma_after, delta, fit_new) {
  cohort    <- simulate_cohort()
  score_old <- prognostic_index(cohort)
  x         <- simulate_x(score_old, lambda)
  surv      <- simulate_nph(score_old + delta * x,
                            gamma_after * score_old + delta * x, H0_ref)
  score_new <- predict(fit_new, newdata = cohort, type = "lp")
  dd        <- cbind(surv, score_old = score_old, score_new = score_new, x = x)

  fit_old_score <- coxph(Surv(time, event) ~ x + score_old, data = dd)  # published score
  fit_new_score <- coxph(Surv(time, event) ~ x + score_new, data = dd)  # re-derived score
  fit_no_adjust <- coxph(Surv(time, event) ~ x,              data = dd)  # no adjustment

  ## perfect (the two-slope model): score coefficient allowed to differ by
  ## period, which is exact under uniform fading
  ## (cut = 1 must match t_switch in simulate_nph)
  long <- survSplit(Surv(time, event) ~ ., data = dd, cut = 1, episode = "period")
  ## timefix = FALSE: simulated continuous times need no tie-rounding, and an
  ## event landing within float tolerance of the cut would otherwise make
  ## aeqSurv error on a zero-length interval (Therneau, tied-times vignette)
  fit_perfect <- coxph(Surv(tstart, time, event) ~ x + score_old:factor(period),
                       data = long, control = coxph.control(timefix = FALSE))

  c(old_score   = unname(coef(fit_old_score)["x"]),
    new_score   = unname(coef(fit_new_score)["x"]),
    perfect     = unname(coef(fit_perfect)["x"]),
    no_adjust   = unname(coef(fit_no_adjust)["x"]),
    p_old_score = summary(fit_old_score)$coefficients["x", "Pr(>|z|)"],
    cor_scores  = cor(score_old, score_new))
}

## ============ Section 7: differential drift ============
## the part of the score carried by admission measurements -- the block that decays
decaying_part <- function(d) {
  as.numeric(BETA$tchdl[d$tchdl] + BETA$sbp[d$sbp] + BETA$hrate[d$hrate] +
             BETA$egfr[d$egfr] + BETA$hb[d$hb] + BETA$killip[d$killip] +
             BETA$ef[d$ef])
}

## x correlated with the decaying block specifically (an NT-proBNP-like variable)
simulate_x_targeted <- function(d, lambda, sd_x = 1) {
  lambda * decaying_part(d) + rnorm(nrow(d), 0, sd_x)
}

## after year one the decaying block keeps only a fraction decay_after of its
## effect: pi_after = pi_before - (1 - decay_after) * decaying_part
derive_new_score_differential <- function(lambda, decay_after, delta,
                                          n_derive = 2e4) {
  train_cohort <- simulate_cohort(n_derive)
  train_pi     <- prognostic_index(train_cohort)
  train_x      <- simulate_x_targeted(train_cohort, lambda)
  train_after  <- train_pi - (1 - decay_after) * decaying_part(train_cohort)
  train_surv   <- simulate_nph(train_pi + delta * train_x,
                               train_after + delta * train_x, H0_ref)
  suppressWarnings(coxph(FORM, data = cbind(train_cohort, train_surv)))
}

one_rep_differential <- function(lambda, decay_after, delta, fit_new) {
  cohort    <- simulate_cohort()
  score_old <- prognostic_index(cohort)
  x         <- simulate_x_targeted(cohort, lambda)
  pi_after  <- score_old - (1 - decay_after) * decaying_part(cohort)
  surv      <- simulate_nph(score_old + delta * x, pi_after + delta * x, H0_ref)
  score_new <- predict(fit_new, newdata = cohort, type = "lp")
  dd        <- cbind(surv, score_old = score_old, score_new = score_new, x = x)

  fit_old_score <- coxph(Surv(time, event) ~ x + score_old, data = dd)
  fit_new_score <- coxph(Surv(time, event) ~ x + score_new, data = dd)
  fit_no_adjust <- coxph(Surv(time, event) ~ x,              data = dd)

  ## (cut = 1 must match t_switch in simulate_nph)
  long <- survSplit(Surv(time, event) ~ ., data = dd, cut = 1, episode = "period")
  ## timefix = FALSE: same zero-length-interval guard as fit_perfect above
  fit_two_slope <- coxph(Surv(tstart, time, event) ~ x + score_old:factor(period),
                         data = long, control = coxph.control(timefix = FALSE))

  c(old_score   = unname(coef(fit_old_score)["x"]),
    new_score   = unname(coef(fit_new_score)["x"]),
    two_slope   = unname(coef(fit_two_slope)["x"]),
    no_adjust   = unname(coef(fit_no_adjust)["x"]),
    p_old_score = summary(fit_old_score)$coefficients["x", "Pr(>|z|)"],
    cor_scores  = cor(score_old, score_new))
}

## ================================================================
## The five experiments, each split into a reps half (run in parallel
## chunks, returns the raw replicate matrix) and a summarise half
## (run once at combine time on the pooled matrix).
## ================================================================

## ---- Section 3: follow-up window ----
scan_followup_reps <- function(admin, nsim) {
  replicate(nsim, {
    cohort    <- simulate_cohort()
    pi_score  <- prognostic_index(cohort)
    full_data <- cbind(cohort, simulate_followup(pi_score, H0_ref, admin = admin),
                       pi = pi_score)
    fit_full <- suppressWarnings(coxph(FORM, data = full_data))
    fit_pi   <- coxph(Surv(time, event) ~ pi, data = full_data)
    blew_up  <- as.integer(any(abs(coef(fit_full)) > 5))
    c(gamma    = unname(coef(fit_pi)["pi"]),
      beta     = unname(coef(fit_full)["prior_cvd"]),
      blew_up  = blew_up,
      n_events = sum(full_data$event))
  })
}

summarise_followup <- function(admin, reps) {
  data.frame(admin     = sprintf("U[%.1f, %.1f]", admin[1], admin[2]),
             events    = round(mean(reps["n_events", ])),
             gamma_hat = round(mean(reps["gamma", ]), 3),
             gamma_sd  = round(sd(reps["gamma", ]), 3),
             beta_hat  = round(mean(reps["beta", ]), 3), # True: 0.329 for prior_cvd
             beta_sd   = round(sd(reps["beta", ]), 3),
             ## blew_up is NA when coef() contained an NA (a rare category was
             ## empty that draw -> degenerate fit); count those as blown up too
             pct_warn  = sprintf("%.1f%%", 100 * mean(reps["blew_up", ] == 1 |
                                                      is.na(reps["blew_up", ]))))
}

## ---- Section 5A: one coefficient changes at year one ----
scan_one_variable_reps <- function(multiplier, nsim) {
  replicate(nsim, {
    cohort    <- simulate_cohort()
    pi_before <- prognostic_index(cohort)
    pi_after  <- pi_before + (multiplier - 1) * BETA$prior_cvd * cohort$prior_cvd
    surv      <- simulate_nph(pi_before, pi_after, H0_ref)
    fit_full <- suppressWarnings(coxph(FORM, data = cbind(cohort, surv),
                                       model = TRUE))
    zph      <- cox.zph(fit_full)$table
    c(beta     = unname(coef(fit_full)["prior_cvd"]),
      p_zph    = zph["prior_cvd", "p"],
      n_events = sum(surv$event))
  })
}

summarise_one_variable <- function(multiplier, reps) {
  data.frame(beta_before = round(BETA$prior_cvd, 3),
             beta_after = round(multiplier * BETA$prior_cvd, 3),
             events   = round(mean(reps["n_events", ])),
             beta_hat = round(mean(reps["beta", ]), 3),
             power    = round(mean(reps["p_zph", ] < 0.05), 3))
}

## ---- Section 5B: the whole score's slope changes at year one ----
scan_whole_score_reps <- function(gamma_after, nsim) {
  replicate(nsim, {
    cohort    <- simulate_cohort()
    pi_before <- prognostic_index(cohort)
    surv      <- simulate_nph(pi_before, gamma_after * pi_before, H0_ref)
    fit_pi    <- coxph(Surv(time, event) ~ pi,
                       data = cbind(cohort, surv, pi = pi_before), model = TRUE)
    zph    <- cox.zph(fit_pi)$table
    c(gamma     = unname(coef(fit_pi)["pi"]),
      p_zph     = zph["pi", "p"],
      ev_before = sum(surv$event & surv$time <= 1),
      ev_after  = sum(surv$event & surv$time > 1))
  })
}

summarise_whole_score <- function(gamma_after, reps) {
  data.frame(gamma_after = gamma_after,
             ev_before = round(mean(reps["ev_before", ])),
             ev_after  = round(mean(reps["ev_after", ])),
             gamma_hat = round(mean(reps["gamma", ]), 3),
             power     = round(mean(reps["p_zph", ] < 0.05), 3))
}

## ---- Section 6: uniform drift, four adjustment strategies ----
run_scenario_reps <- function(lambda, gamma_after, delta, fit_new, nsim) {
  replicate(nsim, one_rep(lambda, gamma_after, delta, fit_new))
}

summarise_scenario <- function(lambda, gamma_after, delta, reps) {
  data.frame(lambda, gamma_after, delta,
             bias_old_score = round(mean(reps["old_score", ]) - delta, 3),
             bias_new_score = round(mean(reps["new_score", ]) - delta, 3),
             bias_perfect   = round(mean(reps["perfect", ])   - delta, 3),
             bias_no_adjust = round(mean(reps["no_adjust", ]) - delta, 3),
             mc_se          = round(max(apply(reps[c("old_score", "new_score",
                                                     "perfect", "no_adjust"), ],
                                              1, sd)) / sqrt(ncol(reps)), 4),
             sd_old_score   = round(sd(reps["old_score", ]), 3),
             pct_signif_old = round(mean(reps["p_old_score", ] < 0.05), 4),
             cor_old_new    = round(mean(reps["cor_scores", ]), 3))
}

## ---- Section 7: differential drift, four adjustment strategies ----
run_scenario_differential_reps <- function(lambda, decay_after, delta, fit_new, nsim) {
  replicate(nsim, one_rep_differential(lambda, decay_after, delta, fit_new))
}

summarise_scenario_differential <- function(lambda, decay_after, delta, reps) {
  data.frame(lambda, decay_after, delta,
             bias_old_score = round(mean(reps["old_score", ]) - delta, 3),
             bias_new_score = round(mean(reps["new_score", ]) - delta, 3),
             bias_two_slope = round(mean(reps["two_slope", ]) - delta, 3),
             bias_no_adjust = round(mean(reps["no_adjust", ]) - delta, 3),
             mc_se          = round(max(apply(reps[c("old_score", "new_score",
                                                     "two_slope", "no_adjust"), ],
                                              1, sd)) / sqrt(ncol(reps)), 4),
             sd_old_score   = round(sd(reps["old_score", ]), 3),
             pct_signif_old = round(mean(reps["p_old_score", ] < 0.05), 4),
             cor_old_new    = round(mean(reps["cor_scores", ]), 3))
}


## ============ Shared experiment grids (run_chunk.R + combine.R) ====
WINDOWS     <- list(c(0.5, 2), c(1, 4), c(1.8, 6), c(8, 15))
MULTIPLIERS <- c(0, 0.5, 1, 2)
GAMMAS      <- c(0, 0.5, 0.75, 1)