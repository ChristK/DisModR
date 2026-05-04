## Joint cross-age simplex on the asthma example.
options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)

asthma <- example_asthma("male")
obs <- list(prevalence        = asthma$observed$prevalence,
            r                 = asthma$observed$remission,
            disease_mortality = asthma$observed$mortality)

paper_inc  <- c(21.86, 14.94, 1.62, 0.16, 0.51, 0.84, 1.14, 0.78, 0.89)

## Sweep smoothness lambda for incidence (which the paper smooths most
## visibly); keep r and f weakly penalised.
lambdas <- c(0, 0.1, 0.5, 1, 2, 5, 10, 25, 100)

cat("lambda_i  RMSE_inc(per1000)  loss_at_optimum\n")
for (lam in lambdas) {
  fit <- solve_dismod_joint(
    age = asthma$inputs$age, observed = obs,
    smoothness = list(i = lam, r = 0.5, f = 1),
    diff_order = 2L,
    warm_start = TRUE
  )
  est <- fit$age_table$incidence_hazard * 1000
  rmse <- sqrt(mean((est - paper_inc)^2))
  cat(sprintf("  %6.2f       %6.3f             %.4g\n",
              lam, rmse, fit$loss))
}

cat("\nBest fit detail (lambda_i = 5):\n")
fit_best <- solve_dismod_joint(
  age = asthma$inputs$age, observed = obs,
  smoothness = list(i = 5, r = 0.5, f = 1)
)
out <- data.frame(
  age          = asthma$inputs$age,
  paper_inc    = paper_inc,
  joint_inc    = round(fit_best$age_table$incidence_hazard * 1000, 3),
  paper_cf     = c(0.02, 0.05, 0.10, 0.07, 0.19, 0.35, 1.38, 4.00, 14.70),
  joint_cf     = round(fit_best$age_table$excess_mortality * 1000, 3),
  paper_rem    = c(45.92, 81.73, 86.18, 28.31, 12.13, 13.39, 28.89,
                   35.47, 32.07),
  joint_rem    = round(fit_best$age_table$remission_hazard * 1000, 3)
)
print(out, row.names = FALSE)
