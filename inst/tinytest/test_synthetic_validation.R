## Round-trip validation against synthetic ground-truth datasets.
##
## We construct a self-consistent dataset by running solve_dismod() on
## known hazards (i, r, f, m), then ask each inverse solver to recover
## those hazards from the model-derived observables (prevalence,
## remission, disease-specific mortality). The deviations are reported
## (cat) as well as asserted (expect_true) so they show up when running
## the suite verbosely.

report <- function(label, err) {
  cat(sprintf("[%s] max_abs = %.3e | max_rel = %.3e\n",
              label, err$max_abs, err$max_rel))
}

dev_summary <- function(rec, truth, mask = NULL) {
  if (is.null(mask)) mask <- rep(TRUE, length(truth))
  rec   <- rec[mask]; truth <- truth[mask]
  abs_e <- abs(rec - truth)
  rel_e <- abs_e / pmax(abs(truth), 1e-9)
  list(max_abs = max(abs_e), max_rel = max(rel_e),
       mean_abs = mean(abs_e), n = sum(mask))
}


## ====================================================================
## SCENARIO 1 -- "general" (non-zero remission)
## ====================================================================
gt <- synthetic_dataset("general")
n  <- length(gt$age)

cat("\n--- SCENARIO: general (non-zero remission) ---\n")
print(gt)


## --- 1a. Bisection inverse for incidence -----------------------------------
rec_i <- solve_dismod_inverse(
  age        = gt$age,
  prevalence = gt$observed$prevalence,
  i = NULL, r = gt$truth$r, f = gt$truth$f, m = gt$truth$m,
  p_init = 0
)
mask_i <- gt$observed$prevalence > 1e-6     # i unidentifiable at p approx 0
mask_i[n] <- FALSE                            # terminal age has no interval
err <- dev_summary(rec_i$age_table$incidence_hazard, gt$truth$i, mask_i)
report("bisection: recover i", err)
expect_true(err$max_abs < 5e-3,
            info = sprintf("bisection-i max_abs = %g", err$max_abs))


## --- 1b. Bisection inverse for excess mortality ----------------------------
rec_f <- solve_dismod_inverse(
  age        = gt$age,
  prevalence = gt$observed$prevalence,
  i = gt$truth$i, r = gt$truth$r, f = NULL, m = gt$truth$m,
  p_init = 0
)
mask_f <- gt$observed$prevalence > 1e-3
mask_f[n] <- FALSE
err <- dev_summary(rec_f$age_table$excess_mortality, gt$truth$f, mask_f)
report("bisection: recover f", err)
expect_true(err$max_abs < 5e-3,
            info = sprintf("bisection-f max_abs = %g", err$max_abs))


## --- 1c. Bisection inverse for remission -----------------------------------
rec_r <- solve_dismod_inverse(
  age        = gt$age,
  prevalence = gt$observed$prevalence,
  i = gt$truth$i, r = NULL, f = gt$truth$f, m = gt$truth$m,
  p_init = 0
)
mask_r <- gt$observed$prevalence > 1e-3
mask_r[n] <- FALSE
err <- dev_summary(rec_r$age_table$remission_hazard, gt$truth$r, mask_r)
report("bisection: recover r", err)
expect_true(err$max_abs < 5e-3,
            info = sprintf("bisection-r max_abs = %g", err$max_abs))


## --- 1d. Sequential simplex (recovers i, r, f from p + b) ------------------
fit_simplex <- solve_dismod_simplex(
  age      = gt$age,
  observed = list(prevalence        = gt$observed$prevalence,
                  r                 = gt$truth$r,
                  disease_mortality = gt$observed$disease_mortality)
)
mask_p <- gt$observed$prevalence > 1e-3 & seq_len(n) < n
err_i <- dev_summary(fit_simplex$age_table$incidence_hazard,
                     gt$truth$i, mask_p)
err_f <- dev_summary(fit_simplex$age_table$excess_mortality,
                     gt$truth$f, mask_p)
report("simplex: recover i", err_i)
report("simplex: recover f", err_f)
expect_true(err_i$max_rel < 0.20,
            info = sprintf("simplex-i max_rel = %g", err_i$max_rel))
expect_true(err_f$max_rel < 0.50,
            info = sprintf("simplex-f max_rel = %g", err_f$max_rel))


## --- 1e. Joint solver ------------------------------------------------------
## Cap iterations so the test runs in seconds, not minutes.
fit_joint <- solve_dismod_joint(
  age        = gt$age,
  observed   = list(prevalence        = gt$observed$prevalence,
                    r                 = gt$truth$r,
                    disease_mortality = gt$observed$disease_mortality),
  smoothness = list(i = 1, r = 1, f = 1),
  warm_start = TRUE,
  control    = list(maxit = 300, factr = 1e9)
)
err_i <- dev_summary(fit_joint$age_table$incidence_hazard,
                     gt$truth$i, mask_p)
err_f <- dev_summary(fit_joint$age_table$excess_mortality,
                     gt$truth$f, mask_p)
report("joint: recover i (lambda=1)", err_i)
report("joint: recover f (lambda=1)", err_f)
## Joint with smoothness can be biased away from the (potentially
## non-smooth) truth, so the tolerance is looser.
expect_true(err_i$max_rel < 0.50,
            info = sprintf("joint-i max_rel = %g", err_i$max_rel))
expect_true(err_f$max_rel < 1.00,
            info = sprintf("joint-f max_rel = %g", err_f$max_rel))


## ====================================================================
## SCENARIO 2 -- "chronic" (r = 0)
## ====================================================================
gt_c <- synthetic_dataset("chronic")

cat("\n--- SCENARIO: chronic (remission = 0) ---\n")
print(gt_c)


## --- 2a. Bisection inverse for incidence -----------------------------------
rec_i_c <- solve_dismod_inverse(
  age        = gt_c$age,
  prevalence = gt_c$observed$prevalence,
  i = NULL, r = gt_c$truth$r, f = gt_c$truth$f, m = gt_c$truth$m,
  p_init = 0
)
mask_i_c <- gt_c$observed$prevalence > 1e-6
mask_i_c[length(gt_c$age)] <- FALSE
err <- dev_summary(rec_i_c$age_table$incidence_hazard,
                   gt_c$truth$i, mask_i_c)
report("chronic bisection: recover i", err)
expect_true(err$max_abs < 5e-3,
            info = sprintf("chronic bisection-i max_abs = %g",
                           err$max_abs))


## --- 2b. Bisection inverse for excess mortality ----------------------------
rec_f_c <- solve_dismod_inverse(
  age        = gt_c$age,
  prevalence = gt_c$observed$prevalence,
  i = gt_c$truth$i, r = gt_c$truth$r, f = NULL, m = gt_c$truth$m,
  p_init = 0
)
mask_f_c <- gt_c$observed$prevalence > 1e-3
mask_f_c[length(gt_c$age)] <- FALSE
err <- dev_summary(rec_f_c$age_table$excess_mortality,
                   gt_c$truth$f, mask_f_c)
report("chronic bisection: recover f", err)
expect_true(err$max_abs < 5e-3,
            info = sprintf("chronic bisection-f max_abs = %g",
                           err$max_abs))


## --- 2c. Sequential simplex on chronic disease -----------------------------
## Mask out ages where the underlying truth is so small that any small
## absolute error explodes in relative terms (chronic disease has near-zero
## incidence in childhood).
fit_simplex_c <- solve_dismod_simplex(
  age      = gt_c$age,
  observed = list(prevalence        = gt_c$observed$prevalence,
                  r                 = gt_c$truth$r,
                  disease_mortality = gt_c$observed$disease_mortality)
)
mask_p_c <- gt_c$observed$prevalence > 1e-3 &
            seq_len(length(gt_c$age)) < length(gt_c$age)
mask_p_c_meaningful <- mask_p_c & gt_c$truth$i > 1e-3
err_i_c <- dev_summary(fit_simplex_c$age_table$incidence_hazard,
                       gt_c$truth$i, mask_p_c_meaningful)
mask_f_c_meaningful <- mask_p_c & gt_c$truth$f > 1e-3
err_f_c <- dev_summary(fit_simplex_c$age_table$excess_mortality,
                       gt_c$truth$f, mask_f_c_meaningful)
report("chronic simplex: recover i", err_i_c)
report("chronic simplex: recover f", err_f_c)
expect_true(err_i_c$max_rel < 0.30,
            info = sprintf("chronic simplex-i max_rel = %g",
                           err_i_c$max_rel))
expect_true(err_f_c$max_rel < 0.50,
            info = sprintf("chronic simplex-f max_rel = %g",
                           err_f_c$max_rel))


## --- 2d. Joint solver on chronic disease -----------------------------------
fit_joint_c <- solve_dismod_joint(
  age        = gt_c$age,
  observed   = list(prevalence        = gt_c$observed$prevalence,
                    r                 = gt_c$truth$r,
                    disease_mortality = gt_c$observed$disease_mortality),
  smoothness = list(i = 1, r = 1, f = 1),
  control    = list(maxit = 300, factr = 1e9)
)
err_i_c <- dev_summary(fit_joint_c$age_table$incidence_hazard,
                       gt_c$truth$i, mask_p_c_meaningful)
err_f_c <- dev_summary(fit_joint_c$age_table$excess_mortality,
                       gt_c$truth$f, mask_f_c_meaningful)
report("chronic joint: recover i (lambda=1)", err_i_c)
report("chronic joint: recover f (lambda=1)", err_f_c)
expect_true(err_i_c$max_rel < 0.60,
            info = sprintf("chronic joint-i max_rel = %g",
                           err_i_c$max_rel))
expect_true(err_f_c$max_rel < 1.00,
            info = sprintf("chronic joint-f max_rel = %g",
                           err_f_c$max_rel))


## --- summary metadata -----------------------------------------------------
expect_inherits(gt,   "dismod_synthetic")
expect_inherits(gt_c, "dismod_synthetic")
expect_equal(gt_c$truth$r, rep(0, length(gt_c$age)),
             info = "chronic scenario has r = 0 by construction")
