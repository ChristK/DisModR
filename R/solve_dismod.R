## ---------------------------------------------------------------------------
## solve_dismod.R
##
## Forward solver, faithful to the two-step calculation procedure described
## in Barendregt et al. 2003, Population Health Metrics 1:4 (page 2,
## "The problem and a solution"):
##
##   STEP 1. Set background mortality m = 0 in the disease dynamics
##           (Eqs. 1-3) and propagate the cohort across age. This yields
##           internally consistent age-specific S, C, D and so prevalence
##           and excess (disease-specific) mortality. The choice m = 0
##           is exact for prevalence, remission, case-fatality and
##           disease-specific mortality because m affects the healthy and
##           diseased compartments identically and so cancels out.
##
##   STEP 2. Use the user-supplied total or background mortality (or RR)
##           to back-out m_other (mortality from all other causes), then
##           compute disease duration via Eqs. 10-14, which DO depend on m.
##
## The cohort starts with 1000 healthy people at the lowest age unless the
## user specifies non-zero p_init or a different population size.
## ---------------------------------------------------------------------------

#' Forward-solve the DisMod II model
#'
#' Propagates a synthetic cohort across age using the two-step procedure
#' of Barendregt et al. (2003): disease dynamics with m = 0, followed by
#' a duration calculation that re-introduces m.
#'
#' @param inputs A \code{\link{dismod_inputs}} object.
#' @param compute_duration Logical; whether to run Eqs. 10-14 to compute
#'   age-specific expected disease duration. Requires either \code{m} or
#'   \code{m_all} to be provided in the inputs. Default \code{TRUE}.
#' @param duration_horizon Integer maximum number of additional years
#'   considered when computing the open-ended Eq. 14 sum, default 200.
#'   Increase only if the disease has very long durations (e.g. lifelong
#'   disability with negligible mortality).
#' @param verbose Logical; print per-age-interval progress.
#'
#' @return An object of class \code{"dismod_fit"} -- a list whose principal
#'   component \code{$age_table} is a one-row-per-age data frame.
#'
#' @details
#' \strong{Step 1 (disease dynamics, m = 0).} Within each interval
#' \eqn{[a_k, a_{k+1})} the rates i, r, f are held constant at the value
#' for the starting age and the closed-form analytical solution of Eqs. 1-3 is
#' applied via \code{\link{propagate_interval}} with \code{m = 0}. The
#' paper writes this solution out explicitly as Eqs. 4-6; that form and
#' the 2x2 matrix exponential we use are mathematically identical
#' (verified to machine precision in the package's tests).
#'
#' Person-years at risk in the interval are computed by the trapezoid rule
#' (paper Eq. 7), prevalence proportion by Eq. 8, and disease-specific
#' (excess) mortality by Eq. 9.
#'
#' \strong{Step 2 (duration).} If \code{compute_duration} is \code{TRUE},
#' the package back-derives \code{m_other} = m_all - p f when only m_all
#' was supplied (page 2 of the paper), and runs the per-future-year
#' recursion of Eqs. 10-14 to obtain expected total years of disease
#' \code{Xa} for someone becoming incident in the interval [a, a+1).
#'
#' @seealso \code{\link{solve_dismod_inverse}} for bisection-based inverse
#'   solving when one of i, r, f is unknown but the other two and prevalence
#'   are; \code{\link{solve_dismod_simplex}} for the paper's full downhill-
#'   simplex inverse procedure that handles over-determined / inconsistent
#'   inputs.
#'
#' @references
#'   Barendregt JJ, van Oortmarssen GJ, Vos T, Murray CJL. A generic model
#'   for the assessment of disease epidemiology: the computational basis of
#'   DisMod II. Population Health Metrics 2003;1(1):4.
#'
#' @examples
#' inp <- example_ihd()
#' fit <- solve_dismod(inp)
#' head(as.data.frame(fit))
#' @importFrom stats median
#' @importFrom data.table data.table
#' @export
solve_dismod <- function(inputs, compute_duration = TRUE,
                         duration_horizon = 200L, verbose = FALSE) {

  if (!inherits(inputs, "dismod_inputs"))
    stop("`inputs` must be a `dismod_inputs` object; ",
         "use dismod_inputs() to construct one.", call. = FALSE)

  age <- inputs$age
  n   <- length(age)
  pop <- inputs$population

  ## ---- STEP 1: disease dynamics with m = 0 (paper Eqs. 1-3, 4-6) --------
  ## Cohort starts with `population` healthy at the youngest age; total
  ## S + C + D stays equal to `population` throughout because m = 0 in this
  ## step (mortality from "all other causes" is added back in Step 2).

  S <- numeric(n); C <- numeric(n); D <- numeric(n)
  S[1] <- (1 - inputs$p_init) * pop
  C[1] <-      inputs$p_init  * pop
  D[1] <- 0

  i_v <- inputs$i; r_v <- inputs$r; f_v <- inputs$f

  inc_cases    <- numeric(n)
  deaths_excess <- numeric(n)
  pyears       <- numeric(n)

  for (k in seq_len(n - 1L)) {
    h <- age[k + 1L] - age[k]
    step <- propagate_interval(c(S[k], C[k]),
                               i = i_v[k], r = r_v[k], f = f_v[k],
                               m = 0,                   # paper's choice
                               h = h)
    S[k + 1L] <- step$state_end[1]
    C[k + 1L] <- step$state_end[2]
    inc_cases[k]    <- step$incident_cases
    deaths_excess[k] <- step$deaths_excess
    D[k + 1L] <- D[k] + deaths_excess[k]

    ## Paper Eq. 7: person-years at risk by trapezoid rule.
    pyears[k] <- 0.5 * h * (S[k] + S[k + 1L] + C[k] + C[k + 1L])

    if (verbose)
      message(sprintf("age %g -> %g: S=%.1f C=%.1f D=%.1f",
                      age[k], age[k + 1L], S[k + 1L], C[k + 1L],
                      D[k + 1L]))
  }

  ## Prevalence proportion (Eq. 8) and disease-specific mortality (Eq. 9).
  prev <- numeric(n)
  bmort <- numeric(n)
  for (k in seq_len(n - 1L)) {
    py <- pyears[k]
    prev[k]  <- if (py > 0) 0.5 * (C[k] + C[k + 1L]) *
                            (age[k + 1L] - age[k]) / py else 0
    bmort[k] <- if (py > 0) (D[k + 1L] - D[k]) / py else 0
  }
  prev[n]  <- prev[n - 1L]      # final age has no following interval
  bmort[n] <- bmort[n - 1L]

  ## ---- STEP 2: derive m_other and compute duration -----------------------
  if (!is.null(inputs$m)) {
    m_other <- inputs$m
  } else if (!is.null(inputs$m_all)) {
    ## m_total = m_other + b_a (disease-specific mortality), per paper.
    ## At cohort scale: m_total = m_other + b_a * (1 - p) ?  -- actually, the
    ## paper's identity is on the *per-population* basis: total mortality of
    ## the population is the weighted sum of healthy-people mortality and
    ## diseased-people mortality. With independence of m_other from disease
    ## status, m_total = m_other + p * f, so:
    m_other <- pmax(inputs$m_all - prev * f_v, 0)
  } else {
    m_other <- NULL                # no mortality input given
  }

  m_all_out <- if (!is.null(m_other)) m_other + prev * f_v else
               rep(NA_real_, n)
  rr_mort   <- if (!is.null(m_other))
                 ifelse(m_other > 0, (m_other + f_v) / m_other, NA_real_)
               else rep(NA_real_, n)

  if (compute_duration && !is.null(m_other)) {
    duration <- .duration_eq10_14(age, i_v, r_v, f_v, m_other,
                                  horizon = duration_horizon)
  } else {
    duration <- rep(NA_real_, n)
  }

  ## Mark counts at the terminal age as NA (no following interval).
  inc_out  <- c(inc_cases[seq_len(n - 1L)], NA_real_)
  dexc_out <- c(deaths_excess[seq_len(n - 1L)], NA_real_)
  py_out   <- c(pyears[seq_len(n - 1L)], NA_real_)

  age_table <- data.table::data.table(
    age                   = age,
    S                     = S,
    C                     = C,
    D                     = D,
    N                     = S + C,        # alive cohort (m=0, so N = pop - D)
    person_years          = py_out,
    prevalence            = prev,
    incidence_hazard      = i_v,
    remission_hazard      = r_v,
    excess_mortality      = f_v,
    background_mortality  = if (!is.null(m_other)) m_other
                             else rep(NA_real_, n),
    all_cause_mortality   = m_all_out,
    rr_mortality          = rr_mort,
    incident_cases        = inc_out,
    deaths_excess         = dexc_out,
    disease_mortality     = bmort,        # Eq. 9 output (= excess mortality
                                          # per person-year at risk)
    duration_years        = duration
  )

  structure(
    list(age_table = age_table,
         inputs    = inputs,
         method    = "barendregt_2003_two_step",
         call      = match.call()),
    class = "dismod_fit"
  )
}


#' @export
print.dismod_fit <- function(x, ...) {
  n <- nrow(x$age_table)
  cat("<DisModR fit:", n, "age points",
      sprintf("(%g--%g years)>", min(x$age_table$age), max(x$age_table$age)),
      "method =", x$method %||% "barendregt_2003_two_step", "\n")
  cat("Median prevalence:",
      signif(median(x$age_table$prevalence, na.rm = TRUE), 3), "\n")
  cat("Total incident cases (over age range):",
      signif(sum(x$age_table$incident_cases, na.rm = TRUE), 4), "\n")
  cat("Total disease deaths (over age range):",
      signif(sum(x$age_table$deaths_excess, na.rm = TRUE), 4), "\n")
  invisible(x)
}


#' @export
summary.dismod_fit <- function(object, ...) {
  tab <- object$age_table
  list(
    n_age_groups        = nrow(tab),
    age_range           = range(tab$age),
    peak_prevalence     = max(tab$prevalence),
    peak_prevalence_at  = tab$age[which.max(tab$prevalence)],
    total_incident      = sum(tab$incident_cases, na.rm = TRUE),
    total_deaths_excess = sum(tab$deaths_excess,  na.rm = TRUE),
    mean_duration_years = mean(tab$duration_years, na.rm = TRUE)
  )
}


#' @export
as.data.frame.dismod_fit <- function(x, row.names = NULL, optional = FALSE,
                                     ...) {
  x$age_table
}
