## combine_derivcheck.R -- pool the nested-design chunks and compare with the
## main run's single-derivation values.
## Per scenario: unconditional bias (mean over all derivations), the
## derivation-to-derivation SD of the conditional bias, its range, and the
## main run's single-derivation bias_new_score for reference.
## usage: Rscript combine_derivcheck.R

files  <- list.files("results", pattern = "^derivcheck_\\d+\\.rds$", full.names = TRUE)
stopifnot(length(files) > 0)
chunks <- lapply(files, readRDS)
main   <- readRDS("results/combined.rds")
cat("combining", length(files), "chunks;",
    sum(sapply(chunks, function(ch) ch$K)), "derivations per scenario\n\n")

pool <- function(experiment, i)
  do.call(rbind, lapply(chunks, function(ch) ch[[experiment]][[i]]))

summarise_nest <- function(scen, experiment, main_tab, keys) {
  m <- chunks[[1]]$m
  do.call(rbind, lapply(seq_len(nrow(scen)), function(i) {
    mat <- pool(experiment, i)
    b   <- mat[, "bias_new"]
    ## observed spread of conditional means = true between-derivation
    ## variance + within-derivation MC error (sd_new^2 / m); subtract it
    within_var <- mean(mat[, "sd_new"]^2) / m
    true_between <- sqrt(pmax(0, var(b) - within_var))
    main_row <- main_tab
    for (k in names(keys)) main_row <- main_row[main_row[[k]] == scen[[keys[k]]][i], ]
    data.frame(scen[i, ],
               uncond_bias   = round(mean(b), 4),
               raw_sd        = round(sd(b), 4),
               deriv_luck_sd = round(true_between, 4),
               range_lo      = round(min(b), 4),
               range_hi      = round(max(b), 4),
               single_deriv  = main_row$bias_new_score[1],
               row.names = NULL)
  }))
}

cat("== Uniform fading: re-derived arm (nested design) ==\n")
u <- summarise_nest(chunks[[1]]$scen_u, "uniform", main$adjustment_results,
                    c(lambda = "lambda", gamma_after = "gamma_after", delta = "delta"))
print(u, row.names = FALSE)

cat("\n== Differential fading: re-derived arm ==\n")
d <- summarise_nest(chunks[[1]]$scen_d, "differential", main$differential_results,
                    c(lambda = "lambda", decay_after = "decay_after", delta = "delta"))
print(d, row.names = FALSE)

saveRDS(list(uniform = u, differential = d), "results/derivcheck_summary.rds")
cat("\nsaved results/derivcheck_summary.rds\n")
cat("Read: 'uncond_bias' is the strategy average over derivations;\n",
    "'deriv_luck_sd' is how much one derivation's luck moves the answer;\n",
    "'single_deriv' is the main run's value -- it should sit inside the range.\n")
