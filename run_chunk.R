## run_chunk.R -- one parallel worker: runs every experiment at nsim replicates
## and saves the RAW replicate matrices (summaries are computed later, on the
## pooled replicates, by combine.R).
## usage: Rscript run_chunk.R <chunk_id> [nsim]
##   production: Rscript run_chunk.R 3        (nsim defaults to 500)
##   testing:    Rscript run_chunk.R 3 5

source("sim_functions.R")
prep   <- readRDS("prep/prep.rds")
H0_ref <- prep$H0_ref            # the scan functions reference this as a global

cli        <- commandArgs(trailingOnly = TRUE)
chunk      <- as.integer(cli[1])
NSIM_CHUNK <- if (length(cli) >= 2) as.integer(cli[2]) else 500
stopifnot(!is.na(chunk), chunk >= 1, NSIM_CHUNK >= 1)

## one independent, non-overlapping random stream per chunk
RNGkind("L'Ecuyer-CMRG")
set.seed(790)
s <- .Random.seed
for (i in seq_len(chunk)) s <- parallel::nextRNGStream(s)
.Random.seed <- s


cat("chunk", chunk, "- section 3 (follow-up windows)\n")
followup <- lapply(WINDOWS, scan_followup_reps, nsim = NSIM_CHUNK)

cat("chunk", chunk, "- section 5A (one coefficient)\n")
one_var  <- lapply(MULTIPLIERS, scan_one_variable_reps, nsim = NSIM_CHUNK)

cat("chunk", chunk, "- section 5B (whole score slope)\n")
whole    <- lapply(GAMMAS, scan_whole_score_reps, nsim = NSIM_CHUNK)

cat("chunk", chunk, "- section 6 (uniform drift)\n")
adjust   <- Map(function(l, g, d, f) run_scenario_reps(l, g, d, f, NSIM_CHUNK),
                prep$scenarios$lambda, prep$scenarios$gamma_after,
                prep$scenarios$delta, prep$fits_new)

cat("chunk", chunk, "- section 7 (differential drift)\n")
diff_drift <- Map(function(l, dc, d, f) run_scenario_differential_reps(l, dc, d, f, NSIM_CHUNK),
                prep$differential_scenarios$lambda,
                prep$differential_scenarios$decay_after,
                prep$differential_scenarios$delta,
                prep$fits_new_diff)

dir.create("results", showWarnings = FALSE)
saveRDS(list(followup = followup, one_var = one_var, whole = whole,
             adjust = adjust, diff = diff_drift),
        sprintf("results/chunk_%02d.rds", chunk))
cat("chunk", chunk, "done:", NSIM_CHUNK, "replicates per scenario\n")
