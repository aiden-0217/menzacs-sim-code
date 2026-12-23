# Can a one-year risk score survive five years of follow-up?

Simulation code for the dissertation *Can a one-year risk score survive five
years of follow-up? A simulation study based on the MENZACS cohort*
(Master of Science in Statistics, The University of Auckland, 2027).

A published risk score for first cardiovascular admission or death after a
first acute coronary syndrome (Earle et al., 2023) was derived to predict
outcomes within one year, but it has been used as an adjuster in analyses with
longer follow-up. This code simulates cohorts of 2015 patients
in which the score is exactly right in the first year and then fades. It asks
two questions. Can the test of proportional hazards detect the fading? And
how biased is the estimated effect of a new variable that is adjusted for the
faded score?

The real-data analyses of Chapter 4 are not included. They use
individual-level data from the Multi-Ethnic New Zealand Study of Acute
Coronary Syndromes (MENZACS), which can be analysed only within the study's
secure environment.

## Files

| file | what it does |
|---|---|
| `sim_functions.R` | every function and constant of the simulation; sourcing it runs nothing |
| `prep.R` | run once: solves the baseline hazard and derives one re-derived score per scenario; writes `prep/prep.rds` |
| `run_chunk.R` | one parallel worker: runs every experiment and saves the raw replicates to `results/chunk_<id>.rds` |
| `combine.R` | pools the chunks and builds the summary tables; writes `results/combined.rds` |
| `derivation_check.R` | nested simulation of the re-derived score: many independent derivations per scenario |
| `combine_derivcheck.R` | pools the nested simulation; writes `results/derivcheck_summary.rds` |
| `fig_coefcompare.R` | Figure 3.2 of the dissertation (`figures/coef-compare.pdf`) |
| `fig_report_extras.R` | Figure 3.1 of the dissertation (`figures/zph-illustration.pdf`) |
| `checks/check_lambda_scale.R` | standard deviations of the score and of the admission block in the simulated world (Section 4.4 of the dissertation) |
| `results/combined.rds` | summary tables of the main run (10,000 replicates per scenario) |
| `results/derivcheck_summary.rds` | summary of the nested simulation |

The two files in `results/` come from the run reported in the dissertation.
The figures and the check therefore run without repeating the simulation.

## Where the inputs come from

The hazard ratios of the 41 coefficients are those published in Table 1 of
Earle et al. (2023). Their logarithms are the true coefficients of the
simulated world. The cohort composition follows Table 2 of the same paper.
Quantities that the published tables do not report are observed counts for the
2015 MENZACS participants supplied by the study investigators. They are stored
in `SUPPLIED` and in the two ejection-fraction entries of `P` in
`sim_functions.R`.

Two points should be noted. The hazard ratio for single-vessel disease is
1.68 rather than the published 1.63. The hazard ratio for sex is applied to
males as printed in the published table. The study team later confirmed that
it applies to females. Neither point affects the conclusions because the
coefficients define the simulated world and every analysis is measured
against that world.

## Experiments

| experiment | key in the chunk files | section in the code comments | section of the dissertation |
|---|---|---|---|
| control: follow-up windows | `followup` | 3 | 3.1 |
| detection: a single coefficient fades | `one_var` | 5A | 3.2 |
| detection: the whole score fades | `whole` | 5B | 3.3 |
| adjustment: uniform fading (24 scenarios) | `adjust` | 6 | 3.4 |
| adjustment: differential fading (12 scenarios) | `diff` | 7 | 3.5 |
| nested simulation | `derivcheck_*.rds` | – | 3.6 |

## Reproducing the results

### Requirements

- R with the `survival` package

Run every command from the root of the repository. The commands below are
written for a Unix shell (macOS or Linux). On Windows, run the same `Rscript`
commands one at a time.

Every random draw is seeded, so a re-run gives the same results as the
original run. Other versions of R or `survival` may change the last digits.
The versions used for the dissertation are listed in Section 2.4 of the
dissertation.

### Full run

```sh
# 1. baseline hazard and the 36 re-derived scores
Rscript prep.R

# 2. main run: 20 chunks x 500 = 10,000 replicates per scenario
mkdir -p logs
for i in $(seq 1 20); do Rscript run_chunk.R $i > logs/chunk_$i.log 2>&1 & done
wait
Rscript combine.R

# 3. nested simulation: 20 chunks x 5 derivations x 500 replicates,
#    giving 100 derivations x 500 replicates per scenario
for i in $(seq 1 20); do Rscript derivation_check.R $i 5 500 > logs/derivcheck_$i.log 2>&1 & done
wait
Rscript combine_derivcheck.R
```

Each chunk draws from its own L'Ecuyer-CMRG random-number stream (seed 790 for
the main run and 791 for the nested simulation, with the stream set by the chunk
number). The chunks are therefore independent and can run in any order or in
parallel. The loops above start all 20 at once. With fewer than 20 processor
cores available, start them in smaller batches. The default number of replicates per derivation in
`derivation_check.R` is 100, so pass both arguments as shown.

### Figures and check

```sh
Rscript fig_coefcompare.R
Rscript fig_report_extras.R
Rscript checks/check_lambda_scale.R sim_functions.R
```

The figures are written to `figures/`.

### Quick test

```sh
Rscript prep.R && Rscript run_chunk.R 1 5 && Rscript combine.R
```

This runs five replicates per scenario, which is enough to check that every
step works. It overwrites `results/combined.rds`, so run it in a separate copy
of the repository or restore the file afterwards with
`git checkout results/combined.rds`.

## Terms in the code and in the dissertation

The code was written before the dissertation settled its vocabulary.

| in the code | in the dissertation |
|---|---|
| drift, stale | fading, faded |
| `old_score` | published score |
| `new_score` | re-derived score |
| `perfect` (uniform), `two_slope` (differential) | two-slope model |
| `no_adjust` | no adjustment |
| `decaying_part()` | admission block *B* |
| `gamma_after` | slope of the score after year one, γ |
| `decay_after` | share of block *B* kept after year one, *d* |
| `lambda` | link between the new variable and the score, λ |
| `delta` | true log hazard ratio of the new variable, δ |
| `H0_ref` | baseline hazard, *h*<sub>0</sub> |

## Reference

Earle, N. J., Poppe, K. K., Rolleston, A., et al. (2023). Prognostic modelling
of clinical outcomes after first-time acute coronary syndrome in New Zealand.
*Heart*, 109(14), 1088–1097. https://doi.org/10.1136/heartjnl-2022-322010

## Licence

MIT. See `LICENSE`.
