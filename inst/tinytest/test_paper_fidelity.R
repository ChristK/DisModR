## Tests that check fidelity to Barendregt et al. 2003.

inp <- example_ihd()


## --- forward solver uses m = 0 in dynamics (paper convention) ---------------
fit <- solve_dismod(inp, compute_duration = FALSE)
tab <- as.data.frame(fit)
total <- tab$S + tab$C + tab$D
expect_equal(total, rep(inp$population, nrow(tab)), tolerance = 1e-6,
             info = "S + C + D conserved when m = 0 (paper Step 1)")


## --- Eqs. 10-14 duration: closed-form converges, non-negative ---------------
X <- dismod_duration(age = inp$age,
                     i = inp$i, r = inp$r, f = inp$f, m = inp$m)
expect_equal(length(X), length(inp$age),
             info = "duration vector has one element per age")
expect_true(all(is.finite(X)),
            info = "duration is finite at every age")
expect_true(all(X >= 0),
            info = "duration is non-negative")
expect_true(all(X[inp$i == 0] < 1e-9),
            info = "duration is zero where incidence is zero")


## --- simplex inverse fits asthma data with low residual loss ----------------
asthma_male <- example_asthma("male")
fit_simplex <- solve_dismod_simplex(
  age = asthma_male$inputs$age,
  observed = list(
    prevalence        = asthma_male$observed$prevalence,
    r                 = asthma_male$observed$remission,
    disease_mortality = asthma_male$observed$mortality
  )
)
losses <- fit_simplex$age_table$loss_at_optimum
losses <- losses[!is.na(losses)]
expect_true(median(losses) < 0.01,
            info = sprintf("median per-age simplex loss = %g",
                           median(losses)))


## --- simplex outputs are non-negative and finite ----------------------------
asthma_female <- example_asthma("female")
fit_female <- solve_dismod_simplex(
  age = asthma_female$inputs$age,
  observed = list(
    prevalence        = asthma_female$observed$prevalence,
    r                 = asthma_female$observed$remission,
    disease_mortality = asthma_female$observed$mortality
  )
)
tab_f <- as.data.frame(fit_female)
for (col in c("incidence_hazard", "remission_hazard", "excess_mortality",
              "prevalence")) {
  v <- tab_f[[col]]
  expect_true(all(is.finite(v)),
              info = sprintf("%s is finite", col))
  expect_true(all(v >= -1e-10),
              info = sprintf("%s is non-negative", col))
}
