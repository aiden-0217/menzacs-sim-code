## prep.R -- run ONCE before the chunks. Fixes the quantities every chunk must
## share: the baseline hazard H0_ref, and one derived new score per scenario
## ("One derivation per scenario, shared across replicates -- as in reality,
##  the score is derived once and then applied everywhere.")
## usage: Rscript prep.R

source("sim_functions.R")
set.seed(790)

H0_ref <- solve_h0(prognostic_index(simulate_cohort(2e5)))
cat("h0 =", round(H0_ref, 4), "\n")

## Section 6 scenario grid + one derivation per scenario
scenarios <- expand.grid(lambda      = c(0, 0.4, 0.8),
                         gamma_after = c(1, 0.75, 0.5, 0),
                         delta       = c(0, 0.18))
cat("deriving", nrow(scenarios), "uniform-drift scores...\n")
fits_new <- Map(derive_new_score,
                scenarios$lambda, scenarios$gamma_after, scenarios$delta)

## Section 7 scenario grid + one derivation per scenario
differential_scenarios <- expand.grid(lambda      = c(0, 0.8),
                                      decay_after = c(1, 0.5, 0),
                                      delta       = c(0, 0.18))
cat("deriving", nrow(differential_scenarios), "differential-drift scores...\n")
fits_new_diff <- Map(derive_new_score_differential,
                     differential_scenarios$lambda,
                     differential_scenarios$decay_after,
                     differential_scenarios$delta)

dir.create("prep", showWarnings = FALSE)
saveRDS(list(H0_ref = H0_ref,
             scenarios = scenarios,
             fits_new = fits_new,
             differential_scenarios = differential_scenarios,
             fits_new_diff = fits_new_diff),
        "prep/prep.rds")
cat("saved prep/prep.rds\n")
