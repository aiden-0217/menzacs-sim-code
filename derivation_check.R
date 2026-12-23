## derivation_check.R -- nested-design add-on for the re-derived arm.
## For every delta = 0.18 scenario, run K independent derivations per chunk,
## each applied to m fresh application cohorts. Across 20 chunks this gives
## 100 derivations x 500 replicates per scenario: the unconditional bias of
## the re-derivation strategy AND its derivation-to-derivation spread.
## The main run (results/chunk_*.rds) is untouched; this uses its own
## RNG stream family (seed 791).
## usage: Rscript derivation_check.R <chunk_id> [K] [m]
##   production: Rscript derivation_check.R 3 5 500    (K = 5, m = 500; the
##               default m is 100, so pass both arguments)
##   testing:    Rscript derivation_check.R 3 1 5

source("sim_functions.R")
prep   <- readRDS("prep/prep.rds")
H0_ref <- prep$H0_ref

cli   <- commandArgs(trailingOnly = TRUE)
chunk <- as.integer(cli[1])
K     <- if (length(cli) >= 2) as.integer(cli[2]) else 5
m     <- if (length(cli) >= 3) as.integer(cli[3]) else 100
stopifnot(!is.na(chunk), chunk >= 1, K >= 1, m >= 1)

RNGkind("L'Ecuyer-CMRG")
set.seed(791)                       # NOT 790: independent of the main run
s <- .Random.seed
for (i in seq_len(chunk)) s <- parallel::nextRNGStream(s)
.Random.seed <- s

scen_u <- subset(prep$scenarios,              delta == 0.18)
scen_d <- subset(prep$differential_scenarios, delta == 0.18)

## one row per derivation: the conditional (given this derivation) mean bias
nest_uniform <- function(lambda, gamma_after, delta) {
  t(sapply(seq_len(K), function(j) {
    fit_new <- derive_new_score(lambda, gamma_after, delta)
    reps    <- replicate(m, one_rep(lambda, gamma_after, delta, fit_new))
    c(bias_new = mean(reps["new_score", ]) - delta,
      bias_old = mean(reps["old_score", ]) - delta,
      sd_new   = sd(reps["new_score", ]))   # within-derivation SD, for the
  }))                                       # between/within decomposition
}

nest_differential <- function(lambda, decay_after, delta) {
  t(sapply(seq_len(K), function(j) {
    fit_new <- derive_new_score_differential(lambda, decay_after, delta)
    reps    <- replicate(m, one_rep_differential(lambda, decay_after, delta, fit_new))
    c(bias_new = mean(reps["new_score", ]) - delta,
      bias_old = mean(reps["old_score", ]) - delta,
      sd_new   = sd(reps["new_score", ]))
  }))
}

cat("chunk", chunk, "- uniform scenarios\n")
uniform <- Map(nest_uniform, scen_u$lambda, scen_u$gamma_after, scen_u$delta)

cat("chunk", chunk, "- differential scenarios\n")
differential <- Map(nest_differential,
                    scen_d$lambda, scen_d$decay_after, scen_d$delta)

dir.create("results", showWarnings = FALSE)
saveRDS(list(uniform = uniform, scen_u = scen_u,
             differential = differential, scen_d = scen_d,
             K = K, m = m),
        sprintf("results/derivcheck_%02d.rds", chunk))
cat("chunk", chunk, "done:", K, "derivations x", m, "replicates per scenario\n")
