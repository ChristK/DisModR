## End-to-end asthma demo: simplex inverse, comparison against paper Table 2
options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)

as_male <- example_asthma("male")
fit <- solve_dismod_simplex(
  age = as_male$inputs$age,
  observed = list(
    prevalence        = as_male$observed$prevalence,
    r                 = as_male$observed$remission,
    disease_mortality = as_male$observed$mortality
  )
)

paper_table2_male <- data.frame(
  age_lower    = c(0, 5, 15, 25, 35, 45, 55, 65, 75),
  paper_inc    = c(21.86, 14.94, 1.62, 0.16, 0.51, 0.84, 1.14, 0.78, 0.89),
  paper_prev   = c(50.57, 124.30, 82.96, 54.48, 47.82, 48.95, 47.34,
                   40.75, 32.76),
  paper_remiss = c(45.92, 81.73, 86.18, 28.31, 12.13, 13.39, 28.89,
                   35.47, 32.07),
  paper_cf     = c(0.02, 0.05, 0.10, 0.07, 0.19, 0.35, 1.38, 4.00, 14.70)
)

out <- data.frame(
  age   = fit$age_table$age,
  inc_paper      = paper_table2_male$paper_inc,
  inc_DisModR    = signif(fit$age_table$incidence_hazard * 1000, 4),
  prev_paper     = paper_table2_male$paper_prev,
  prev_DisModR   = signif(fit$age_table$prevalence * 1000, 4),
  rem_paper      = paper_table2_male$paper_remiss,
  rem_DisModR    = signif(fit$age_table$remission_hazard * 1000, 4),
  cf_paper       = paper_table2_male$paper_cf,
  cf_DisModR     = signif(fit$age_table$excess_mortality * 1000, 4),
  loss           = signif(fit$age_table$loss_at_optimum, 3)
)

cat("\n--- Asthma males: DisModR vs paper Table 2 ---\n")
cat("(rates per 1000 population per person-year)\n\n")
print(out, row.names = FALSE)

cat("\nRemission and case fatality (heavily weighted in the loss) match\n")
cat("the paper closely. Incidence and prevalence depart because the paper\n")
cat("applies spline smoothing of inputs which DisModR does not yet implement.\n")
