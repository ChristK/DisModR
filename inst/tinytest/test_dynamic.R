## Tests for the dynamic-mode forward solver (time trends).

inp <- example_ihd()


## --- zero trends => identical to steady-state solve_dismod() ----------------
fit_steady  <- solve_dismod(inp, compute_duration = FALSE)
fit_dynamic <- solve_dismod_dynamic(inp, trend = list())

expect_equal(fit_dynamic$age_table$prevalence,
             fit_steady$age_table$prevalence,
             tolerance = 1e-9,
             info = "no-trend dynamic == steady-state prevalence")
expect_equal(fit_dynamic$age_table$S,
             fit_steady$age_table$S,
             tolerance = 1e-6,
             info = "no-trend dynamic S matches steady-state")
expect_equal(fit_dynamic$age_table$C,
             fit_steady$age_table$C,
             tolerance = 1e-6,
             info = "no-trend dynamic C matches steady-state")


## --- declining-incidence trend => higher prevalence at older ages -----------
## With incidence higher in the past, today's older cohorts accumulated
## more disease over their lifetime; their prevalence at the reference
## year should exceed steady-state.
fit_decl <- solve_dismod_dynamic(inp,
                                 trend = list(i = 0.98))
old <- inp$age >= 65
expect_true(all(fit_decl$age_table$prevalence[old] >=
                fit_steady$age_table$prevalence[old] - 1e-9),
            info = "prevalence at old ages >= steady-state when i declined")
expect_true(any(fit_decl$age_table$prevalence[old] >
                fit_steady$age_table$prevalence[old] + 1e-3),
            info = "prevalence at old ages strictly higher (>= 0.001)")


## --- rising-incidence trend => lower prevalence at older ages ---------------
fit_rise <- solve_dismod_dynamic(inp,
                                 trend = list(i = 1.02))
expect_true(all(fit_rise$age_table$prevalence[old] <=
                fit_steady$age_table$prevalence[old] + 1e-9),
            info = "prevalence at old ages <= steady-state when i rose")


## --- trend specifiable as scalar / vector / function (equivalent) ----------
trend_scalar <- list(i = 0.98)
trend_vector <- list(i = (1 / 0.98) ^ (0:120))    # explicit per-year-back
trend_function <- list(i = function(yob) 0.98^(-yob))

p_scalar <- solve_dismod_dynamic(inp, trend = trend_scalar)$age_table$prevalence
p_vec    <- solve_dismod_dynamic(inp, trend = trend_vector)$age_table$prevalence
p_fun    <- solve_dismod_dynamic(inp, trend = trend_function)$age_table$prevalence

expect_equal(p_scalar, p_vec, tolerance = 1e-6,
             info = "scalar trend == vector form")
expect_equal(p_scalar, p_fun, tolerance = 1e-6,
             info = "scalar trend == function form")


## --- input validation ------------------------------------------------------
expect_error(solve_dismod_dynamic(inp, trend = list(foo = 1)),
             info = "rejects unknown trend names")
expect_error(solve_dismod_dynamic(inp, trend = "spline"),
             info = "rejects non-list trend")
expect_error(solve_dismod_dynamic("not_a_dismod_inputs", trend = list()),
             info = "rejects non-inputs first arg")


## --- result class and metadata ---------------------------------------------
expect_inherits(fit_dynamic, "dismod_fit",
                info = "dynamic returns dismod_fit")
expect_equal(fit_dynamic$method, "barendregt_2003_dynamic",
             info = "method tag set")
expect_equal(fit_decl$reference_year, 2020,
             info = "reference year recorded (default)")
