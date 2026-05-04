options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)
inp <- example_ihd()
fit <- solve_dismod(inp)
rec <- solve_dismod_inverse(
  age = fit$age_table$age,
  prevalence = fit$age_table$prevalence,
  i = inp$i, r = inp$r, f = NULL, m = inp$m, p_init = inp$p_init
)
cmp <- data.frame(
  age          = inp$age,
  prev         = signif(fit$age_table$prevalence, 4),
  truth_f      = inp$f,
  rec_f        = signif(rec$age_table$excess_mortality, 5),
  err          = signif(abs(rec$age_table$excess_mortality - inp$f), 4),
  identifiable = fit$age_table$prevalence > 1e-3
)
print(cmp, row.names = FALSE)
