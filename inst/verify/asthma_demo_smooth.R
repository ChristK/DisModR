## Asthma simplex with input smoothing - compare against paper Table 2.
options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)

asthma <- example_asthma("male")
obs <- list(prevalence        = asthma$observed$prevalence,
            r                 = asthma$observed$remission,
            disease_mortality = asthma$observed$mortality)

run <- function(smooth_arg) {
  fit <- solve_dismod_simplex(
    age = asthma$inputs$age, observed = obs,
    smooth = smooth_arg
  )
  fit$age_table$incidence_hazard * 1000   # per 1000 to match paper
}

paper_inc <- c(21.86, 14.94, 1.62, 0.16, 0.51, 0.84, 1.14, 0.78, 0.89)

## Sigmoid / exponential are appropriate only for monotone-shaped curves;
## asthma remission is non-monotone with age, so we apply parametric forms
## only to prevalence and use spline for the others.
methods <- list(
  none = NULL,
  spline = "spline",
  sigmoid_prev = list(prevalence = "sigmoid",
                      r = "spline", disease_mortality = "spline"),
  exponential_mort = list(prevalence = "spline", r = "spline",
                          disease_mortality = "exponential"),
  moving_average = "moving_average"
)
out <- sapply(methods, run)
out <- cbind(age = asthma$inputs$age, paper_inc = paper_inc,
             round(out, 3))
print(out)

cat("\nRMSE vs paper Table 2:\n")
for (m in names(methods)) {
  est <- run(methods[[m]])
  rmse <- sqrt(mean((est - paper_inc)^2))
  cat(sprintf("  %-15s  %.3f\n", m, rmse))
}
