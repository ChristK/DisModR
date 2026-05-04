## ---------------------------------------------------------------------------
## inverse.R
##
## Inverse solver: given age-specific prevalence and any two of {i, r, f},
## recover the third by per-age-interval bisection. This is the classic
## DisMod II "three out of seven" use case (Barendregt 2003 sec. 4).
##
## Strategy
## --------
## We loop forward across age intervals. At each interval starting at age
## a_k we know the state (S_k, C_k) and want to choose the unknown rate
## (i, r, or f) such that, after propagating the interval with the supplied
## values of the other two rates and m, the model-predicted prevalence at
## age a_{k+1} matches the observed prevalence p_{k+1}. The function being
## inverted is monotone in each of i, r, f over the realistic range, so a
## simple bisection within [0, upper] is robust and converges in <30
## iterations to machine precision.
##
## Edge cases handled:
##   * If observed p_{k+1} >= p_k and the unknown is r (remission), no
##     non-negative r will satisfy the equation -- we return r = 0 with a
##     warning.
##   * If observed p_{k+1} < p_k * (1-h*(r+f+m)) and the unknown is i,
##     no non-negative i will satisfy -- we return i = 0 with a warning.
## ---------------------------------------------------------------------------

#' Inverse-solve for an unknown DisMod rate from observed prevalence
#'
#' Given age-specific prevalence and any two of \{i, r, f\}, recover the
#' missing rate by bisection over each age interval.
#'
#' @param age Numeric vector of age-group left edges; must match the length
#'   of \code{prevalence} and the supplied rate vectors.
#' @param prevalence Numeric vector of observed age-specific prevalence
#'   (proportion in \[0,1\]).
#' @param i,r,f Numeric vectors of the *known* hazards (per person-year).
#'   Exactly one of these three must be \code{NULL} -- that one will be
#'   solved for.
#' @param m Numeric vector of background mortality (per person-year), or
#'   \code{NULL} if \code{m_all} is supplied.
#' @param m_all Numeric vector of all-cause mortality, alternative to
#'   \code{m}.
#' @param p_init Optional starting prevalence; defaults to
#'   \code{prevalence[1]}.
#' @param population Population size at the youngest age (just for scaling).
#' @param upper Upper bracket for the bisection; default 10 per person-year
#'   (extremely high but covers any plausible epi rate).
#' @param maxit Maximum bisection iterations per interval.
#' @param tol Absolute tolerance on prevalence agreement.
#'
#' @return A \code{dismod_fit} object whose \code{$age_table} contains the
#'   inferred rate alongside everything \code{\link{solve_dismod}} returns.
#'
#' @details
#' Within each interval the prevalence at the right edge is a smooth,
#' monotone function of the unknown rate, holding all other rates and the
#' starting state fixed. We exploit this by bisection rather than analytic
#' inversion: the analytical inversion of the matrix-exponential equation
#' for each of i, r, or f is messy and offers no real precision advantage
#' once h, the rates, and the state are non-trivial.
#'
#' @examples
#' inp <- example_ihd()
#' fit <- solve_dismod(inp)
#' ## Now pretend we lost incidence and want to recover it from prevalence:
#' rec <- solve_dismod_inverse(
#'   age        = fit$age_table$age,
#'   prevalence = fit$age_table$prevalence,
#'   i          = NULL,
#'   r          = inp$r,
#'   f          = inp$f,
#'   m          = if (!is.null(inp$m)) inp$m else NULL,
#'   m_all      = if (!is.null(inp$m_all)) inp$m_all else NULL
#' )
#' max(abs(rec$age_table$incidence_hazard - inp$i))   # tiny
#' @export
solve_dismod_inverse <- function(age, prevalence,
                                 i = NULL, r = NULL, f = NULL,
                                 m = NULL, m_all = NULL,
                                 p_init = NULL, population = 1e5,
                                 upper = 10, maxit = 60, tol = 1e-9) {

  if (sum(is.null(i), is.null(r), is.null(f)) != 1L)
    stop("Exactly one of `i`, `r`, `f` must be NULL ",
         "(the rate to solve for).", call. = FALSE)
  if (is.null(m) == is.null(m_all))
    stop("Supply exactly one of `m` or `m_all`.", call. = FALSE)
  n <- length(age)
  if (length(prevalence) != n)
    stop("`prevalence` length does not match `age`.", call. = FALSE)
  if (any(prevalence < 0 | prevalence > 1))
    stop("`prevalence` must be in [0, 1].", call. = FALSE)
  if (any(diff(age) <= 0))
    stop("`age` must be strictly increasing.", call. = FALSE)

  unknown <- if (is.null(i)) "i" else if (is.null(r)) "r" else "f"

  recycle <- function(x, name) {
    if (is.null(x)) return(NULL)
    if (length(x) == 1L) x <- rep(x, n)
    if (length(x) != n) stop(sprintf("`%s` length mismatch.", name),
                             call. = FALSE)
    x
  }
  i_v <- recycle(i, "i") %||% rep(NA_real_, n)
  r_v <- recycle(r, "r") %||% rep(NA_real_, n)
  f_v <- recycle(f, "f") %||% rep(NA_real_, n)
  m_v <- recycle(m, "m"); ma_v <- recycle(m_all, "m_all")

  if (is.null(p_init)) p_init <- prevalence[1]

  ## Allocate state.
  S <- numeric(n); C <- numeric(n)
  S[1] <- 1 - p_init; C[1] <- p_init
  unknown_v <- numeric(n)

  for (k in seq_len(n - 1L)) {
    h <- age[k + 1L] - age[k]
    ## Match the paper's Eq. 8 trapezoid-average prevalence across the
    ## interval, which is what solve_dismod() returns at index k. (The
    ## previous version mistakenly compared model output to prevalence[k+1],
    ## i.e. the average over the *next* age group, which gave silently
    ## wrong inversions.)
    p_target <- prevalence[k]

    eval_step <- function(theta) {
      i_k <- if (unknown == "i") theta else i_v[k]
      r_k <- if (unknown == "r") theta else r_v[k]
      f_k <- if (unknown == "f") theta else f_v[k]
      ## Prevalence dynamics are independent of background mortality m
      ## (paper's central observation, "The problem and a solution"). We
      ## propagate with m = 0 so the inverse solver is numerically
      ## identical to solve_dismod()'s forward step, making the round-trip
      ## exact rather than only Riccati-equivalent.
      step <- propagate_interval(c(S[k], C[k]),
                                 i = i_k, r = r_k, f = f_k, m = 0,
                                 h = h)
      ## Interval-average prevalence (paper Eq. 8): trapezoid rule using
      ## the start state (S[k], C[k]) and the propagated end state.
      C_int <- C[k] + step$state_end[2]
      N_int <- S[k] + C[k] + step$state_end[1] + step$state_end[2]
      p_end <- if (N_int > 0) C_int / N_int else 0
      list(p_end = p_end, step = step)
    }

    ## Bisection on theta in [lo, hi]. f(theta) = predicted p - target p.
    ## For unknown == "i": predicted p is increasing in theta. For
    ## unknown == "r" or "f": predicted p is decreasing in theta. The sign
    ## change is detected automatically from the bracket evaluations.
    lo <- 0; hi <- upper
    p_lo  <- eval_step(lo)$p_end
    p_hi  <- eval_step(hi)$p_end
    f_lo  <- p_lo - p_target
    f_hi  <- p_hi - p_target

    ## Empirical identifiability check: if the predicted prevalence is
    ## essentially the same at both bracket endpoints, the interval carries
    ## no information about the unknown rate (e.g. C[k] is essentially zero
    ## so f cannot be identified, or S[k] is essentially zero so i cannot
    ## be identified). Set theta = 0 and propagate with that, which
    ## preserves the cohort state correctly.
    if (abs(p_hi - p_lo) < tol) {
      theta <- 0
      step_zero <- eval_step(theta)
      S[k + 1L] <- step_zero$step$state_end[1]
      C[k + 1L] <- step_zero$step$state_end[2]
      unknown_v[k] <- 0
      if (unknown == "i") i_v[k] <- 0
      if (unknown == "r") r_v[k] <- 0
      if (unknown == "f") f_v[k] <- 0
      next
    }

    ## Treat residuals smaller than the bisection tolerance as already
    ## solved. This avoids spurious "Cannot bracket" warnings at the
    ## numerical-noise floor.
    if (abs(f_lo) < tol) {
      theta <- lo; f_chosen <- f_lo
    } else if (abs(f_hi) < tol) {
      theta <- hi; f_chosen <- f_hi
    } else if (sign(f_lo) == sign(f_hi)) {
      ## Bracketing failed even though there's some sensitivity. Pick
      ## theta = 0 (the conservative choice) so the cohort state is not
      ## distorted by an extreme upper-bound choice.
      theta    <- lo
      f_chosen <- f_lo
      if (abs(f_chosen) > 0.01 * max(p_target, 1e-6)) {
        warning(sprintf(
          "Cannot bracket the inverse for unknown=%s in interval [%g, %g): ",
          unknown, age[k], age[k + 1L]),
          sprintf("residual prevalence error = %g", abs(f_chosen)),
          call. = FALSE)
      }
    } else {
      ## Standard bisection.
      for (it in seq_len(maxit)) {
        mid   <- (lo + hi) / 2
        f_mid <- eval_step(mid)$p_end - p_target
        if (sign(f_mid) == sign(f_lo)) { lo <- mid; f_lo <- f_mid }
        else                            { hi <- mid; f_hi <- f_mid }
        if (abs(f_mid) < tol) break
      }
      theta <- (lo + hi) / 2
    }

    final <- eval_step(theta)
    S[k + 1L] <- final$step$state_end[1]
    C[k + 1L] <- final$step$state_end[2]
    unknown_v[k] <- theta

    ## Stash derived rates back into the appropriate vector.
    if (unknown == "i") i_v[k] <- theta
    if (unknown == "r") r_v[k] <- theta
    if (unknown == "f") f_v[k] <- theta
  }
  ## Carry the final-but-one inferred value into the terminal slot for
  ## display purposes; no interval follows so it has no operational meaning.
  unknown_v[n] <- unknown_v[n - 1L]
  if (unknown == "i") i_v[n] <- unknown_v[n]
  if (unknown == "r") r_v[n] <- unknown_v[n]
  if (unknown == "f") f_v[n] <- unknown_v[n]

  ## Re-run the forward solver with the recovered rate so we get the full
  ## standard output table (counts, durations, etc.) for free.
  inp_full <- dismod_inputs(
    age   = age, i = i_v, r = r_v, f = f_v,
    m     = if (!is.null(m_v))  m_v else NULL,
    m_all = if (!is.null(ma_v)) ma_v else NULL,
    p_init = p_init, population = population
  )
  fit <- solve_dismod(inp_full)
  fit$inverse_unknown <- unknown
  fit$observed_prevalence <- prevalence
  fit
}


## Tiny null-coalescing helper, used above. We avoid taking a rlang dep.
`%||%` <- function(a, b) if (is.null(a)) b else a
