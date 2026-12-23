## combine.R -- pools the raw replicate matrices from every results/chunk_*.rds,
## computes the summary tables of Chapter 3 of the dissertation, and saves them
## to results/combined.rds.
## usage: Rscript combine.R

source("sim_functions.R")
prep <- readRDS("prep/prep.rds")

files  <- list.files("results", pattern = "^chunk_\\d+\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)
chunks <- lapply(files, readRDS)
cat("combining", length(files), "chunks\n")

## cbind the same experiment/scenario across chunks -> one metrics x total-reps matrix
pool <- function(experiment, i)
  do.call(cbind, lapply(chunks, function(ch) ch[[experiment]][[i]]))


followup_results <- do.call(rbind, lapply(seq_along(WINDOWS), function(i)
  summarise_followup(WINDOWS[[i]], pool("followup", i))))

one_variable_results <- do.call(rbind, lapply(seq_along(MULTIPLIERS), function(i)
  summarise_one_variable(MULTIPLIERS[i], pool("one_var", i))))

whole_score_results <- do.call(rbind, lapply(seq_along(GAMMAS), function(i)
  summarise_whole_score(GAMMAS[i], pool("whole", i))))

adjustment_results <- do.call(rbind, lapply(seq_len(nrow(prep$scenarios)), function(i)
  summarise_scenario(prep$scenarios$lambda[i], prep$scenarios$gamma_after[i],
                     prep$scenarios$delta[i], pool("adjust", i))))
## sort into reading order
adjustment_results <- adjustment_results[
  order(-adjustment_results$delta, -adjustment_results$lambda,
        -adjustment_results$gamma_after), ]

differential_results <- do.call(rbind,
  lapply(seq_len(nrow(prep$differential_scenarios)), function(i)
    summarise_scenario_differential(prep$differential_scenarios$lambda[i],
                                    prep$differential_scenarios$decay_after[i],
                                    prep$differential_scenarios$delta[i],
                                    pool("diff", i))))
differential_results <- differential_results[
  order(-differential_results$delta, -differential_results$lambda,
        -differential_results$decay_after), ]

n_total <- ncol(pool("followup", 1))
cat("replicates per scenario:", n_total, "\n")

saveRDS(list(followup_results     = followup_results,
             one_variable_results = one_variable_results,
             whole_score_results  = whole_score_results,
             adjustment_results   = adjustment_results,
             differential_results = differential_results,
             n_replicates         = n_total,
             H0_ref               = prep$H0_ref),
        "results/combined.rds")
cat("saved results/combined.rds\n")

## terminal preview with readable headers (combined.rds keeps the raw names)
show <- function(df, headers, title) {
  cat("\n==", title, "==\n")
  colnames(df) <- headers
  print(df, row.names = FALSE)
}

show(followup_results,
     c("window (years)", "events", "slope: mean", "slope: sd",
       "prior CVD: mean", "prior CVD: sd", "% unstable"),
     "Section 3: follow-up window (control)")

show(one_variable_results,
     c("effect before yr1", "effect after yr1", "events",
       "fitted effect", "power"),
     "Section 5A: one coefficient changes")

show(whole_score_results,
     c("strength after yr1", "events before", "events after",
       "fitted strength", "power"),
     "Section 5B: whole-score slope changes")

show(subset(adjustment_results, lambda > 0 & delta == 0.18,
            select = c(lambda, gamma_after, bias_old_score, bias_new_score,
                       bias_perfect, bias_no_adjust)),
     c("link (lambda)", "strength kept", "bias: old", "bias: re-derived",
       "bias: perfect", "bias: no-adjust"),
     "Section 6: uniform drift (delta = 0.18)")

show(subset(differential_results, lambda > 0 & delta == 0.18,
            select = c(decay_after, bias_old_score, bias_new_score,
                       bias_two_slope, bias_no_adjust)),
     c("block kept", "bias: old", "bias: re-derived", "bias: two-slope",
       "bias: no-adjust"),
     "Section 7: differential drift (delta = 0.18)")
