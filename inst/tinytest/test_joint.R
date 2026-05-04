## Tests for the joint cross-age inverse solver.

asthma <- example_asthma("male")
obs <- list(prevalence        = asthma$observed$prevalence,
            r                 = asthma$observed$remission,
            disease_mortality = asthma$observed$mortality)


## --- joint solver runs and returns a dismod_fit -----------------------------
fit <- solve_dismod_joint(
  age = asthma$inputs$age, observed = obs,
  smoothness = list(i = 1, r = 1, f = 1),
  warm_start = TRUE
)
expect_inherits(fit, "dismod_fit",
                info = "joint solver returns a dismod_fit")
expect_equal(fit$method, "barendregt_2003_joint",
             info = "method tag is barendregt_2003_joint")


## --- outputs are non-negative ----------------------------------------------
tab <- as.data.frame(fit)
for (col in c("incidence_hazard", "remission_hazard", "excess_mortality",
              "prevalence")) {
  v <- tab[[col]]
  expect_true(all(is.finite(v)),
              info = sprintf("%s is finite", col))
  expect_true(all(v >= -1e-10),
              info = sprintf("%s is non-negative", col))
}


## --- smoothness slot is recorded -------------------------------------------
expect_equal(fit$smoothness, list(i = 1, r = 1, f = 1),
             info = "smoothness setting recorded on fit")
expect_equal(fit$diff_order, 2L,
             info = "default diff_order is 2")


## --- higher smoothness produces flatter trajectories -----------------------
fit_low  <- solve_dismod_joint(age = asthma$inputs$age, observed = obs,
                                smoothness = list(i = 0,  r = 0, f = 0))
fit_high <- solve_dismod_joint(age = asthma$inputs$age, observed = obs,
                                smoothness = list(i = 50, r = 50, f = 50))
roughness <- function(x, k = 2L) sum(diff(log(pmax(x, 1e-9)),
                                          differences = k)^2)
rough_low  <- roughness(fit_low$age_table$incidence_hazard)
rough_high <- roughness(fit_high$age_table$incidence_hazard)
expect_true(rough_high <= rough_low * 1.01,
            info = sprintf(
              "higher lambda gives smoother log-incidence (%.4f <= %.4f)",
              rough_high, rough_low))
