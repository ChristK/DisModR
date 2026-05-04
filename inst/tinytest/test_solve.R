## End-to-end tests for the forward and inverse solvers on the IHD
## teaching example.

inp <- example_ihd()
fit <- solve_dismod(inp)


## --- forward solve produces sane outputs -----------------------------------
expect_inherits(fit, "dismod_fit",
                info = "solve_dismod returns dismod_fit")
tab <- as.data.frame(fit)
expect_equal(nrow(tab), length(inp$age),
             info = "one row per input age")
expect_true(all(tab$prevalence >= 0 & tab$prevalence <= 1),
            info = "prevalence in [0, 1]")
expect_true(all(tab$S >= 0),
            info = "S non-negative")
expect_true(all(tab$C >= 0),
            info = "C non-negative")
## With m=0 in dynamics, S + C + D conserves the starting cohort size.
expect_equal(tab$N[1] + tab$D[1], inp$population, tolerance = 1e-6,
             info = "S+C+D = cohort at age 0")
expect_equal(tab$N[length(tab$N)] + tab$D[length(tab$D)],
             inp$population, tolerance = 1e-3,
             info = "S+C+D conserved at terminal age")


## --- forward -> inverse round-trip recovers incidence ----------------------
rec_i <- solve_dismod_inverse(
  age        = tab$age,
  prevalence = tab$prevalence,
  i = NULL, r = inp$r, f = inp$f, m = inp$m,
  p_init = inp$p_init
)
n   <- length(inp$i)
rng <- seq_len(n - 1L)
has_signal <- tab$prevalence[rng]      > 1e-6 |
              tab$prevalence[rng + 1L] > 1e-6
err_i <- abs(rec_i$age_table$incidence_hazard[rng][has_signal] -
             inp$i[rng][has_signal])
expect_true(max(err_i) < 1e-3,
            info = sprintf("incidence round-trip max err = %g", max(err_i)))


## --- forward -> inverse round-trip recovers excess mortality ---------------
rec_f <- solve_dismod_inverse(
  age        = tab$age,
  prevalence = tab$prevalence,
  i = inp$i, r = inp$r, f = NULL, m = inp$m,
  p_init = inp$p_init
)
identifiable <- tab$prevalence > 1e-3
identifiable[length(inp$f)] <- FALSE
err_f <- abs(rec_f$age_table$excess_mortality[identifiable] -
             inp$f[identifiable])
expect_true(max(err_f) < 1e-3,
            info = sprintf("excess-mortality round-trip max err = %g",
                           max(err_f)))


## --- dismod_inputs validation ----------------------------------------------
expect_error(dismod_inputs(age = c(0, -1), i = 0, m = 0.01),
             info = "negative age rejected")
expect_error(dismod_inputs(age = c(0, 5, 5), i = 0, m = 0.01),
             info = "non-monotone age rejected")
expect_error(dismod_inputs(age = c(0, 5),  i = -0.01, m = 0.01),
             info = "negative i rejected")
expect_error(dismod_inputs(age = c(0, 5),  i = 0),
             info = "missing m and m_all rejected")
expect_error(dismod_inputs(age = c(0, 5),  i = 0, m = 0.01, m_all = 0.02),
             info = "supplying both m and m_all rejected")


## --- uncertainty wrapper produces coherent summary -------------------------
unc <- dismod_uncertainty(
  inputs = inp,
  se     = list(i = inp$i * 0.10, f = inp$f * 0.10),
  n_sims = 100,
  seed   = 1
)
expect_equal(sort(names(unc$summary)),
             sort(c("age", "quantity", "p2.5", "p50", "p97.5")),
             info = "uncertainty summary has expected columns")
prev <- unc$summary[unc$summary$quantity == "prevalence", ]
expect_true(all(prev$p2.5 <= prev$p50),
            info = "lower band <= median")
expect_true(all(prev$p50  <= prev$p97.5),
            info = "median <= upper band")
