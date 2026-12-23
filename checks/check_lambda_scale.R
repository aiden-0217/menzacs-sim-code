## check_lambda_scale.R -- standard deviations of the score (PI) and of the
## admission block B in the simulated world, and the correlations that the
## lambda settings imply (Section 4.4 of the dissertation).
## usage: Rscript checks/check_lambda_scale.R sim_functions.R
suppressMessages(library(survival))
source(commandArgs(trailingOnly = TRUE)[1])
set.seed(4242)
d  <- simulate_cohort(200000)
pi <- prognostic_index(d); B <- decaying_part(d)
cat("sd(PI) =", round(sd(pi), 3), " sd(B) =", round(sd(B), 3), " cor(PI, B) =", round(cor(pi, B), 3), "\n")
for (lam in c(0.4, 0.8)) {
  x1 <- lam * pi + rnorm(length(pi)); x2 <- lam * B + rnorm(length(B))
  cat("lambda", lam, ": cor(x, PI) uniform design =", round(cor(x1, pi), 3),
      "| differential design: cor(x, B) =", round(cor(x2, B), 3), " cor(x, PI) =", round(cor(x2, pi), 3), "\n")
}
