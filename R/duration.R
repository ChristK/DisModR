## ---------------------------------------------------------------------------
## duration.R
##
## Implementation of Eqs. 10-14 from Barendregt et al. 2003 -- expected
## total years lived with disease for a person who became incident in the
## age interval [a, a+1).
##
## Notation (paper -> code):
##   beta_a        = r_a + f_a + m_a      total hazard to leave diseased state
##   y_{a,d}       probability of still being in the diseased state d years
##                 after incidence (the survival function of disease
##                 residence)
##   x_{a,d}       contribution of duration in [d-1, d) to total years
##                 lived with disease
##   X_a           = sum over d of x_{a,d} = expected total disease years
##                 for a person becoming incident in [a, a+1)
##
## Eq. 10  (first-year survival to end of [a, a+1)):
##   y_{a, 1} = i_a / (i_a - beta_a) * (e^{-beta_a} - e^{-i_a})
##              if i_a != beta_a, else y_{a,1} = e^{-i_a} (or e^{-beta_a}
##              after L'Hopital)
##
## Eq. 11  (first-year duration contribution):
##   x_{a, 1} = i_a / (i_a - beta_a) *
##              [ (1 - e^{-i_a}) / i_a - (1 - e^{-beta_a}) / beta_a ]
##              ... again with L'Hopital fallback
##
## Eqs. 12, 13  (subsequent years; cohort is "in" the diseased state and
## simply ages, so no incidence term):
##   y_{a, k+1} = y_{a, k} * e^{-beta_{a+k}}
##   x_{a, k+1} = y_{a, k} * (1 - e^{-beta_{a+k}}) / beta_{a+k}
##
## Eq. 14:
##   X_a = sum_{k=1..inf} x_{a, k}
##
## In practice the sum converges geometrically because beta is bounded
## below by m at high age, so we truncate at `horizon` years.
## ---------------------------------------------------------------------------

#' Expected total years lived with disease (paper Eqs. 10-14)
#'
#' For each age interval [a, a+1) compute the expected total number of
#' years of disease that a person who becomes incident in that interval
#' will accumulate over their remaining lifetime, accounting for remission,
#' excess mortality, and background mortality (the latter via age-specific
#' \code{m}).
#'
#' @param age Numeric vector of age-group left edges. Need not be 1-year
#'   intervals; the function adapts the local interval width.
#' @param i,r,f,m Numeric vectors of age-specific hazards (per person-year).
#'   Must all be the same length as \code{age}.
#' @param horizon Integer maximum number of additional years considered.
#'   Default 200 is more than enough for realistic human disease durations.
#'
#' @return Numeric vector of length \code{length(age)} giving \eqn{X_a}.
#'   The final age is filled by repeating the second-to-last value.
#'
#' @details
#' The paper writes Eqs. 10-14 for unit-width intervals and uses an
#' open-ended sum. We adapt to arbitrary interval width \eqn{h_k} by
#' replacing the "1" in the first-year exponentials with \eqn{h_k} and by
#' iterating Eqs. 12-13 across the actual age grid (with constant rates
#' within each subsequent interval). When the age grid is finer than
#' annual the \eqn{horizon} parameter is interpreted in years, not steps.
#'
#' @export
dismod_duration <- function(age, i, r, f, m, horizon = 200L) {
  .duration_eq10_14(age = age, i = i, r = r, f = f, m = m,
                    horizon = horizon)
}


.duration_eq10_14 <- function(age, i, r, f, m, horizon = 200L) {

  n <- length(age)
  stopifnot(length(i) == n, length(r) == n,
            length(f) == n, length(m) == n)

  ## Working "per-year" rates. We expand the user's age grid into 1-year
  ## intervals up to (max(age) + horizon) using piecewise-constant
  ## interpolation, since Eqs. 12-13 step year by year and the rates
  ## change between the user's age groups. This keeps the code simple
  ## and avoids stitching together multiple interval widths in the
  ## recursion.
  age_max  <- max(age)
  yrs      <- seq(min(age), age_max + horizon, by = 1)
  .at_year <- function(vec) {
    ## piecewise-constant lookup: rate at year y is rate of the user's
    ## age group whose left edge is the largest age <= y.
    idx <- findInterval(yrs, age, all.inside = FALSE)
    idx <- pmax(idx, 1L)
    vec[idx]
  }
  i_y <- .at_year(i)
  r_y <- .at_year(r)
  f_y <- .at_year(f)
  m_y <- .at_year(m)
  beta_y <- r_y + f_y + m_y
  n_y    <- length(yrs)

  ## We compute X for each year of incidence within the user's age range,
  ## then aggregate up to the user's age groups.
  X_year <- numeric(n_y)
  for (a_idx in seq_along(yrs)) {
    a <- yrs[a_idx]
    if (a >= age_max + horizon) break

    i_a    <- i_y[a_idx]
    beta_a <- beta_y[a_idx]

    ## Eq. 10: y_{a, 1} -- joint probability "became incident in [0,1) AND
    ## still in diseased state at d=1" per starting-healthy person at age a.
    ## Derived as
    ##   y_{a,1} = integral_0^1 i e^{-i tau} e^{-beta (1-tau)} dtau
    ##           = i / (i - beta) * (e^{-beta} - e^{-i}).
    if (abs(i_a - beta_a) > 1e-12) {
      y1 <- i_a / (i_a - beta_a) * (exp(-beta_a) - exp(-i_a))
    } else {
      ## L'Hopital limit as i_a -> beta_a: y_1 = i_a * e^{-i_a}.
      y1 <- i_a * exp(-i_a)
    }
    ## Eq. 11: x_{a, 1} -- expected person-years in the diseased state during
    ## the first year, per starting-healthy person at age a. By integration,
    ##   x_{a,1} = (1/beta) [ (1 - e^{-i}) - y_{a,1} ]
    ##           = i / (i - beta) * [ (1 - e^{-beta})/beta - (1 - e^{-i})/i ].
    ## Both forms are algebraically identical; we use the second to match the
    ## paper's Eq. 11 (with the sign convention term_beta - term_i).
    if (abs(i_a - beta_a) > 1e-12) {
      term_i    <- if (i_a    > 1e-12) (1 - exp(-i_a))    / i_a    else 1
      term_beta <- if (beta_a > 1e-12) (1 - exp(-beta_a)) / beta_a else 1
      x1 <- i_a / (i_a - beta_a) * (term_beta - term_i)
    } else {
      ## L'Hopital fallback when i_a == beta_a:
      ##   x_{a,1} = (1 - (1 + i_a) e^{-i_a}) / i_a.
      x1 <- if (i_a > 1e-12) (1 - (1 + i_a) * exp(-i_a)) / i_a else 0.5
    }

    X <- x1
    y <- y1
    ## Eqs. 12, 13: iterate forward.
    k_max <- min(n_y - a_idx, horizon)
    for (k in seq_len(k_max - 1L)) {
      step_idx <- a_idx + k                # rates at age (a + k)
      b_now    <- beta_y[step_idx]
      e_b      <- exp(-b_now)
      x_next   <- if (b_now > 1e-12) y * (1 - e_b) / b_now else y
      y        <- y * e_b
      X        <- X + x_next
      if (y < 1e-12) break                 # cohort is essentially gone
    }
    X_year[a_idx] <- X
  }

  ## Aggregate yearly X back to the user's age grid: report the X for the
  ## first 1-year sub-interval of each age group as the group's value.
  out <- numeric(n)
  for (k in seq_len(n)) {
    yr_idx <- match(age[k], yrs)
    if (!is.na(yr_idx)) out[k] <- X_year[yr_idx]
  }
  out[n] <- if (n >= 2L) out[n - 1L] else NA_real_
  out
}
