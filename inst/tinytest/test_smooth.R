## Tests for the input smoothing / interpolation / curve fitting routines.

set.seed(20260504)

## --- synthetic 4-parameter logistic with noise ------------------------------
age <- seq(0, 95, by = 5)
truth_sigmoid <- 0 + (0.05 - 0) / (1 + exp(-0.15 * (age - 60)))
obs_sigmoid <- pmax(truth_sigmoid + rnorm(length(age), 0, 0.003), 0)


## --- spline recovers the underlying curve ----------------------------------
fit_sp <- dismod_smooth(age, obs_sigmoid, method = "spline", link = "log")
expect_inherits(fit_sp, "dismod_smooth")
expect_equal(length(fit_sp$fitted), length(age))
expect_true(all(fit_sp$fitted >= 0),
            info = "log link keeps spline fit non-negative")
err_sp <- max(abs(fit_sp$fitted - truth_sigmoid))
expect_true(err_sp < 0.02,
            info = sprintf("spline recovers truth within 0.02 (got %g)",
                           err_sp))


## --- sigmoid recovers the underlying curve very tightly ---------------------
fit_sig <- dismod_smooth(age, obs_sigmoid, method = "sigmoid")
expect_equal(setdiff(c("a0", "d", "k", "L"), names(fit_sig$params)),
             character(0),
             info = "sigmoid params include a0, d, k, L")
err_sig <- max(abs(fit_sig$fitted - truth_sigmoid))
expect_true(err_sig < 0.005,
            info = sprintf("sigmoid recovers truth within 0.005 (got %g)",
                           err_sig))


## --- exponential rise-to-asymptote curve ------------------------------------
truth_exp <- 0.10 * (1 - exp(-0.04 * pmax(age - 20, 0)))
obs_exp   <- pmax(truth_exp + rnorm(length(age), 0, 0.003), 0)
fit_exp <- dismod_smooth(age, obs_exp, method = "exponential")
expect_equal(setdiff(c("a0", "k", "L"), names(fit_exp$params)),
             character(0),
             info = "exponential params include a0, k, L")
err_exp <- max(abs(fit_exp$fitted - truth_exp))
expect_true(err_exp < 0.01,
            info = sprintf("exponential recovers truth within 0.01 (got %g)",
                           err_exp))


## --- polynomial fit is order-of-magnitude correct ---------------------------
fit_poly <- dismod_smooth(age, obs_sigmoid, method = "polynomial",
                          degree = 5)
expect_true(length(fit_poly$params) == 6L,  # intercept + 5 powers
            info = "polynomial degree 5 produces 6 coefficients")
err_poly <- max(abs(fit_poly$fitted - truth_sigmoid))
expect_true(err_poly < 0.02,
            info = sprintf("polynomial(5) recovers within 0.02 (got %g)",
                           err_poly))


## --- moving average smooths but stays close to data -------------------------
fit_ma <- dismod_smooth(age, obs_sigmoid, method = "moving_average",
                        period = 10)
expect_true(all(fit_ma$fitted >= 0))
expect_true(all(abs(fit_ma$fitted - obs_sigmoid) < 0.02),
            info = "moving average stays near observations")


## --- linear interpolation passes through the data points --------------------
fit_lin <- dismod_smooth(age, obs_sigmoid, method = "linear",
                         link = "identity")
expect_equal(fit_lin$fitted, obs_sigmoid, tolerance = 1e-12,
             info = "linear interp through input ages = input values")


## --- cubic spline interpolation also passes through points ------------------
fit_cs <- dismod_smooth(age, obs_sigmoid, method = "cubic_spline",
                        link = "identity")
expect_equal(fit_cs$fitted, obs_sigmoid, tolerance = 1e-10,
             info = "cubic spline interp through input = input")


## --- monotone fit is non-decreasing -----------------------------------------
fit_mono <- dismod_smooth(age, obs_sigmoid, method = "monotone",
                          link = "log")
expect_true(all(diff(fit_mono$fitted) >= -1e-10),
            info = "monotone fit is non-decreasing in age")


## --- predict() function matches fitted at input ages ------------------------
expect_equal(fit_sp$predict(age), fit_sp$fitted, tolerance = 1e-10,
             info = "predict at input ages == fitted")


## --- input validation -------------------------------------------------------
expect_error(dismod_smooth(c(0, 5), c(1, 2), method = "spline"),
             info = "rejects fewer than 3 points")
expect_error(dismod_smooth(c(0, 5, 10), c(1, NA, NA), method = "spline"),
             info = "rejects fewer than 3 non-NA points")
expect_error(dismod_smooth(c(0, 5, 10), c(1, 2), method = "spline"),
             info = "rejects length mismatch")
expect_error(dismod_smooth(c(0, NA, 10), c(1, 2, 3), method = "spline"),
             info = "rejects non-finite age")


## --- smooth_dismod_inputs() applies sensible default links ------------------
asthma <- example_asthma("male")
sm <- smooth_dismod_inputs(
  list(prevalence        = asthma$observed$prevalence,
       r                 = asthma$observed$remission,
       disease_mortality = asthma$observed$mortality),
  age = asthma$inputs$age,
  methods = "spline"
)
expect_true(all(sm$prevalence >= 0 & sm$prevalence <= 1),
            info = "smoothed prevalence stays in [0, 1] (logit link)")
expect_true(all(sm$r >= 0),
            info = "smoothed remission non-negative (log link)")
expect_true(all(sm$disease_mortality >= 0),
            info = "smoothed disease mortality non-negative")


## --- smoothing in solve_dismod_simplex() --------------------------------
fit_sm <- solve_dismod_simplex(
  age = asthma$inputs$age,
  observed = list(
    prevalence        = asthma$observed$prevalence,
    r                 = asthma$observed$remission,
    disease_mortality = asthma$observed$mortality
  ),
  smooth = "spline"
)
expect_true(!is.null(fit_sm$smoothed_inputs),
            info = "smoothed inputs returned alongside the fit")
expect_inherits(fit_sm, "dismod_fit")
expect_true(all(fit_sm$age_table$incidence_hazard >= 0),
            info = "back-calculated incidence non-negative after smoothing")
