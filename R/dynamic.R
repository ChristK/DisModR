## ---------------------------------------------------------------------------
## dynamic.R
##
## Dynamic-mode (time-trend) forward solver. From Barendregt et al. 2003,
## page 5 ("Trends in disease epidemiology") and the dismod2_notes.doc
## release notes:
##
##   Equations 1-3 describe a life table cohort, which when interpreted as
##   a cross-sectional population implies steady state. With past trends
##   on the transition hazards, DisMod II switches to a fully dynamic
##   calculation: each age in the cross-section is a different cohort that
##   lived through its own history of rates.
##
## Steady-state mode (solve_dismod()): the rate at age k is the same
## regardless of which cohort. The cross-section IS the cohort.
##
## Dynamic mode (this file): given baseline rates at the *reference year*
## and a trend function that maps "years before reference" to a
## multiplier, the cohort that is age `a` at reference experienced rate
##
##     rate(k, when at age k) = baseline(k) * trend(a - k)
##
## We simulate each age's cohort separately (in 1-year steps) and
## assemble the cross-section by reading off the cohort state at age `a`.
##
## Trend specification:
##   * NULL or missing -- constant 1.0;
##   * scalar -- annual multiplicative change going forward in time, so a
##     trend of 0.98 means rates decline 2% per year forward, equivalently
##     rates were higher in the past by 1/0.98 per year compounded;
##   * numeric vector -- vec[y + 1] for y = 0, 1, 2, ... years before
##     reference. Beyond the vector's length the last value is held flat.
##   * function -- function(years_before_reference) -> multiplier; called
##     vectorised on a non-negative integer vector.
##
## Trends are not age-specific (matches the original DisMod II convention
## per the help / release notes), although a user wanting age-specific
## trends can supply a function and inject age dependence externally.
## ---------------------------------------------------------------------------


#' Dynamic-mode forward solve with past trends
#'
#' Build an age-specific cross-section at a reference year by simulating
#' each age's cohort through the history of rates implied by user-supplied
#' time trends. The reference-year rates supplied in \code{inputs} are the
#' baseline; multiplicative trends shift those rates back through time.
#'
#' @param inputs A \code{\link{dismod_inputs}} object containing the
#'   *reference-year* age-specific baseline rates.
#' @param trend A named list with optional elements \code{i}, \code{r},
#'   \code{f}, \code{m}, or \code{m_all}, each one of:
#'   \describe{
#'     \item{Scalar}{Annual multiplicative change going \emph{forward} in
#'           time. e.g.\ \code{trend = list(i = 0.98)} means incidence
#'           declines 2\% per year so 30 years ago it was
#'           \code{1/0.98^30 \%~~\% 1.83} times the current level.}
#'     \item{Numeric vector}{\code{vec[y + 1]} = multiplier when the
#'           cohort was \code{y} years before the reference year.
#'           Beyond the vector's length the last value is held constant.}
#'     \item{Function}{\code{function(years_before_reference)} returning
#'           the multiplier; called vectorised.}
#'   }
#'   Quantities not named here keep a constant multiplier of 1.
#' @param reference_year Integer / numeric calendar year that the
#'   \code{inputs} represent. Recorded on the returned fit for
#'   bookkeeping; does not affect the calculation. Default 2020.
#' @param step_years Numeric step used for the per-year-of-life
#'   simulation. Default 1, matching DisMod II. Smaller values give more
#'   precision at the cost of run time.
#' @param compute_duration Logical, default \code{FALSE}. Duration in
#'   dynamic mode is conceptually awkward (each age's cohort lived
#'   through different m_other) and is not yet implemented properly; the
#'   value is set to \code{NA} when this is \code{FALSE}.
#'
#' @return A \code{dismod_fit} object analogous to that returned by
#'   \code{\link{solve_dismod}}, with extra slots \code{$trend},
#'   \code{$reference_year}, and \code{$method = "barendregt_2003_dynamic"}.
#'
#' @details
#' Algorithm. For each age \eqn{a} in the input grid:
#' \enumerate{
#'   \item Initialise the cohort at age 0, time \eqn{t_{ref} - a}, with
#'         state \eqn{(S = N, C = p_{init} N)}.
#'   \item Step in 1-year increments from age 0 to age \eqn{a},
#'         applying \eqn{baseline_q(k) \cdot trend_q(a - k)} for each
#'         rate \eqn{q \in \{i, r, f\}}.
#'   \item Record the resulting \eqn{(S_a, C_a)} as this age's cross-section
#'         value at the reference year.
#' }
#' Prevalence and excess-mortality outputs are then computed exactly as in
#' the steady-state forward solver. Background mortality \eqn{m} is held
#' at zero in the dynamics (the paper's two-step convention); a trend on
#' \code{m_all} is recorded for downstream use but does not feed into the
#' core dynamics.
#'
#' Compatibility check. With \code{trend = list()} (no trends) the result
#' should be numerically identical to \code{\link{solve_dismod}} on the
#' same inputs (when \code{compute_duration = FALSE}); this is asserted in
#' the test suite.
#'
#' @examples
#' inp <- example_ihd()
#' ## 2% per year decline in incidence, 1% per year decline in case fatality
#' fit_steady  <- solve_dismod(inp, compute_duration = FALSE)
#' fit_dynamic <- solve_dismod_dynamic(
#'   inp,
#'   trend = list(i = 0.98, f = 0.99),
#'   reference_year = 2025
#' )
#' ## With incidence higher in the past, prevalence at older ages is
#' ## elevated relative to steady-state.
#' tail(cbind(steady = fit_steady$age_table$prevalence,
#'            dynamic = fit_dynamic$age_table$prevalence))
#'
#' @importFrom data.table data.table
#' @export
solve_dismod_dynamic <- function(inputs,
                                 trend            = list(),
                                 reference_year   = 2020,
                                 step_years       = 1,
                                 compute_duration = FALSE) {

  if (!inherits(inputs, "dismod_inputs"))
    stop("`inputs` must be a `dismod_inputs` object.", call. = FALSE)
  if (!is.list(trend))
    stop("`trend` must be a list.", call. = FALSE)

  bad <- setdiff(names(trend), c("i", "r", "f", "m", "m_all"))
  if (length(bad))
    stop("Unknown trend names: ", paste(bad, collapse = ", "),
         call. = FALSE)
  if (step_years <= 0)
    stop("`step_years` must be positive.", call. = FALSE)

  age <- inputs$age
  n   <- length(age)
  pop <- inputs$population

  ## Build trend lookup functions.
  trend_fns <- lapply(c("i", "r", "f", "m", "m_all"),
                      function(nm) .make_trend_fn(trend[[nm]]))
  names(trend_fns) <- c("i", "r", "f", "m", "m_all")

  ## Piecewise-constant lookup of baseline rates for any age k.
  baseline_lookup <- function(vec) {
    function(k) {
      if (length(vec) == 0L) return(rep(0, length(k)))
      idx <- findInterval(k, age, all.inside = TRUE)
      idx <- pmax(idx, 1L)
      vec[idx]
    }
  }
  base_i <- baseline_lookup(inputs$i)
  base_r <- baseline_lookup(inputs$r)
  base_f <- baseline_lookup(inputs$f)

  ## ------- per-age cohort simulation ---------------------------------------
  S_cs <- numeric(n); C_cs <- numeric(n); D_cs <- numeric(n)
  inc_cs <- numeric(n); dE_cs <- numeric(n); py_cs <- numeric(n)

  for (idx in seq_len(n)) {
    a_target <- age[idx]
    state <- c((1 - inputs$p_init) * pop, inputs$p_init * pop)
    D     <- 0

    if (a_target > 0) {
      ## Step from age 0 to age a_target in `step_years`-year increments.
      n_steps <- ceiling(a_target / step_years)
      h <- a_target / n_steps          # so we exactly hit a_target
      for (s in seq_len(n_steps)) {
        k_now <- (s - 1L) * h          # age at start of this step
        years_before_reference <- a_target - k_now
        i_k <- base_i(k_now) * trend_fns$i(years_before_reference)
        r_k <- base_r(k_now) * trend_fns$r(years_before_reference)
        f_k <- base_f(k_now) * trend_fns$f(years_before_reference)
        step <- propagate_interval(state, i_k, r_k, f_k, m = 0, h = h)
        state <- as.numeric(step$state_end)
        D     <- D + step$deaths_excess
      }
    }
    S_cs[idx] <- state[1]
    C_cs[idx] <- state[2]
    D_cs[idx] <- D

    ## --- one-year forward "look-ahead" to compute prevalence (Eq. 8) /
    ##     incidence count (i*S*h) / disease mortality (f*C*h) at this
    ##     age, using the rates this cohort would experience over the
    ##     next year (still at the reference year by convention -- the
    ##     "instantaneous cross-sectional" rate). For consistency with
    ##     steady-state solve_dismod() output we use the same trapezoid
    ##     formula on a 1-year forward step.
    h_fwd <- if (idx < n) age[idx + 1L] - age[idx] else 1
    if (idx < n && h_fwd > 0) {
      i_a <- base_i(a_target) * trend_fns$i(0)
      r_a <- base_r(a_target) * trend_fns$r(0)
      f_a <- base_f(a_target) * trend_fns$f(0)
      step_fwd <- propagate_interval(state, i_a, r_a, f_a,
                                     m = 0, h = h_fwd)
      end_fwd  <- step_fwd$state_end
      py_cs[idx] <- 0.5 * h_fwd *
                   (state[1] + end_fwd[1] + state[2] + end_fwd[2])
      inc_cs[idx] <- step_fwd$incident_cases
      dE_cs[idx]  <- step_fwd$deaths_excess
    }
  }
  py_cs[n]  <- NA_real_
  inc_cs[n] <- NA_real_
  dE_cs[n]  <- NA_real_

  ## ------- prevalence / mortality / hazards at the reference year ---------
  ## Use the same trapezoid-averaged prevalence (paper Eq. 8) as
  ## solve_dismod() so that the no-trend case matches exactly. The
  ## look-ahead-step end state used to compute py_cs is already a
  ## consistent next-age cohort projection.
  N <- S_cs + C_cs
  prev <- numeric(n)
  for (idx in seq_len(n - 1L)) {
    h_fwd <- age[idx + 1L] - age[idx]
    if (is.finite(py_cs[idx]) && py_cs[idx] > 0) {
      ## We need C at age + h_fwd from this cohort's lookahead, plus
      ## S at age + h_fwd, to apply the trapezoid. Re-run the lookahead
      ## here for clarity (cheap because per-age):
      i_a <- base_i(age[idx]) * trend_fns$i(0)
      r_a <- base_r(age[idx]) * trend_fns$r(0)
      f_a <- base_f(age[idx]) * trend_fns$f(0)
      step_fwd <- propagate_interval(c(S_cs[idx], C_cs[idx]),
                                     i_a, r_a, f_a, m = 0, h = h_fwd)
      end_fwd <- step_fwd$state_end
      C_avg <- 0.5 * (C_cs[idx] + end_fwd[2]) * h_fwd
      prev[idx] <- C_avg / py_cs[idx]
    } else {
      prev[idx] <- if (N[idx] > 0) C_cs[idx] / N[idx] else 0
    }
  }
  prev[n] <- if (n >= 2L) prev[n - 1L] else 0

  i_ref <- base_i(age) * trend_fns$i(0)
  r_ref <- base_r(age) * trend_fns$r(0)
  f_ref <- base_f(age) * trend_fns$f(0)

  ## All-cause and background mortality at reference, optionally with
  ## trend on m_all only (used informationally; not in the dynamics).
  if (!is.null(inputs$m)) {
    m_ref <- inputs$m * trend_fns$m(0)
  } else if (!is.null(inputs$m_all)) {
    m_all_ref <- inputs$m_all * trend_fns$m_all(0)
    m_ref <- pmax(m_all_ref - prev * f_ref, 0)
  } else {
    m_ref <- rep(NA_real_, n)
  }
  m_all_out <- if (all(is.finite(m_ref))) m_ref + prev * f_ref
               else rep(NA_real_, n)
  rr_out <- ifelse(is.finite(m_ref) & m_ref > 0,
                   (m_ref + f_ref) / m_ref, NA_real_)

  duration <- rep(NA_real_, n)   # not implemented for dynamic mode

  age_table <- data.table::data.table(
    age                  = age,
    S                    = S_cs,
    C                    = C_cs,
    D                    = D_cs,
    N                    = N,
    person_years         = py_cs,
    prevalence           = prev,
    incidence_hazard     = i_ref,
    remission_hazard     = r_ref,
    excess_mortality     = f_ref,
    background_mortality = m_ref,
    all_cause_mortality  = m_all_out,
    rr_mortality         = rr_out,
    incident_cases       = inc_cs,
    deaths_excess        = dE_cs,
    disease_mortality    = ifelse(is.finite(py_cs) & py_cs > 0,
                                  dE_cs / py_cs, NA_real_),
    duration_years       = duration
  )

  structure(
    list(age_table      = age_table,
         inputs         = inputs,
         method         = "barendregt_2003_dynamic",
         trend          = trend,
         reference_year = reference_year,
         step_years     = step_years,
         call           = match.call()),
    class = "dismod_fit"
  )
}


## --- internal helper: build a function-of-years-before from any spec -----
.make_trend_fn <- function(spec) {
  if (is.null(spec))
    return(function(yob) rep(1, length(yob)))
  if (is.function(spec)) return(spec)
  if (is.numeric(spec) && length(spec) == 1L) {
    ## Scalar = annual multiplicative change going FORWARD in time.
    ## Rate y years before reference = baseline * spec^(-y).
    return(function(yob) spec^(-yob))
  }
  if (is.numeric(spec)) {
    n <- length(spec)
    return(function(yob) {
      idx <- pmin(pmax(round(yob), 0), n - 1) + 1L
      spec[idx]
    })
  }
  stop("Unsupported trend specification (must be NULL, scalar, ",
       "numeric vector, or function).", call. = FALSE)
}
