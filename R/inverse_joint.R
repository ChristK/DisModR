## ---------------------------------------------------------------------------
## inverse_joint.R
##
## Joint cross-age inverse solver. Where solve_dismod_simplex() solves one
## age group at a time (the original DisMod II default), this routine
## optimises 3 * n_age parameters simultaneously and adds smoothness
## penalties on each parameter trajectory across age. This is needed to
## reproduce results like Barendregt et al. 2003 Table 2 where the
## published outputs are clearly smoothed across neighbouring age groups.
##
## Parameter vector layout (length 3 * n):
##   theta = [ log(i_1+eps), ..., log(i_n+eps),
##             log(r_1+eps), ..., log(r_n+eps),
##             log(f_1+eps), ..., log(f_n+eps) ]
## working in log space enforces non-negativity and tends to give a
## better-conditioned optimisation surface.
##
## Total loss:
##   L = sum_k sum_q w_q * ((pred_k(q; theta) - obs_k(q)) / scale_k(q))^2
##       + lambda_i * sum_k (Delta^d log_i)_k^2
##       + lambda_r * sum_k (Delta^d log_r)_k^2
##       + lambda_f * sum_k (Delta^d log_f)_k^2
##
## with d-th-order differences (default d = 2). The default lambdas are
## scale-aware so the user does not have to fiddle with them in most
## cases.
## ---------------------------------------------------------------------------

#' Joint cross-age inverse solver with smoothness penalties
#'
#' Optimises age-specific incidence, remission and excess-mortality
#' hazards \emph{jointly} across all age groups, using L-BFGS-B with
#' second-difference smoothness penalties on each rate trajectory.
#' Where \code{\link{solve_dismod_simplex}} fits each age group
#' independently (and so closely matches the user's possibly noisy
#' inputs), this routine smooths information across neighbouring age
#' groups and tends to recover the published DisMod II outputs more
#' faithfully.
#'
#' @param age Numeric vector of age-group left edges.
#' @param observed Named list of observed quantities. Names should be a
#'   subset of \code{c("i", "r", "f", "prevalence", "disease_mortality")}.
#'   Each is a numeric vector of length \code{length(age)}; \code{NA}s
#'   are allowed and are skipped in the loss.
#' @param weights Optional named numeric vector of relative weights, one
#'   per quantity. Defaults to 1 for each observed quantity.
#' @param smoothness Named list of penalty strengths for each rate. A
#'   higher value pulls the trajectory toward smoother shapes.
#'   Default \code{list(i = 1, r = 1, f = 1)}; the value is multiplied
#'   internally by the number of data residuals, so the absolute scale
#'   is comparable across data sets of different size.
#' @param diff_order Integer order of differences for the penalty
#'   (1 = first differences -> linear trends preferred; 2 = second
#'   differences -> quadratic trends preferred; default 2).
#' @param m_all Numeric vector of all-cause mortality, used for the
#'   duration calculation in the returned fit. May be \code{NULL}.
#' @param p_init Initial prevalence at the youngest age; default 0.
#' @param population Cohort size at the youngest age.
#' @param starts Named list of starting values \code{i0, r0, f0} (single
#'   numeric scalars used at every age) or a 3 x n_age matrix of
#'   age-specific initial values. If \code{warm_start = TRUE}, the
#'   age-by-age simplex result is used to seed instead.
#' @param warm_start Logical. If \code{TRUE} (the default), runs
#'   \code{solve_dismod_simplex()} first and uses its per-age estimates
#'   as the initial values.
#' @param method One of \code{"L-BFGS-B"} (default; with non-negativity
#'   bounds via the log parameterisation; gradient by finite difference)
#'   or \code{"Nelder-Mead"}. L-BFGS-B is much faster for this
#'   moderately-high-dimensional problem.
#' @param control List passed to \code{\link[stats]{optim}}; defaults to
#'   \code{list(maxit = 5000, factr = 1e7)} for L-BFGS-B.
#'
#' @return A \code{dismod_fit} object with a \code{$smoothness} entry
#'   recording the penalty strengths used and a \code{$loss} entry with
#'   the total loss at the optimum.
#'
#' @details
#' The smoothness penalties act on the log-scale trajectories
#' \code{log(i + eps)} etc., not on the raw rates. This means the
#' penalty is invariant to multiplicative rescaling of any single rate
#' (so doubling all incidence values gives the same penalty cost), which
#' matches the heuristic that "incidence increases by a factor of 2
#' between age 50 and 60" should incur the same smoothness cost as
#' "incidence increases from 0.001 to 0.002" rather than from 0.1 to 0.2.
#'
#' @examples
#' \dontrun{
#' as <- example_asthma("male")
#' fit_joint <- solve_dismod_joint(
#'   age = as$inputs$age,
#'   observed = list(prevalence        = as$observed$prevalence,
#'                   r                 = as$observed$remission,
#'                   disease_mortality = as$observed$mortality),
#'   smoothness = list(i = 5, r = 1, f = 5)
#' )
#' as.data.frame(fit_joint)[, c("age", "incidence_hazard")]
#' }
#' @importFrom stats optim setNames
#' @importFrom utils modifyList
#' @export
solve_dismod_joint <- function(age, observed,
                               weights    = NULL,
                               smoothness = list(i = 1, r = 1, f = 1),
                               diff_order = 2L,
                               m_all      = NULL,
                               p_init     = 0,
                               population = 1000,
                               starts     = list(i0 = 0.01, r0 = 0.05,
                                                 f0 = 0.001),
                               warm_start = TRUE,
                               method     = c("L-BFGS-B", "Nelder-Mead"),
                               control    = NULL) {

  method <- match.arg(method)

  obs <- as.list(observed)
  valid_q <- c("i", "r", "f", "prevalence", "disease_mortality")
  bad <- setdiff(names(obs), valid_q)
  if (length(bad))
    stop("Unknown observed quantities: ", paste(bad, collapse = ", "),
         ". Allowed: ", paste(valid_q, collapse = ", "), call. = FALSE)
  n <- length(age)
  for (q in names(obs))
    if (length(obs[[q]]) != n)
      stop(sprintf("`observed$%s` length mismatch with `age`.", q),
           call. = FALSE)

  if (is.null(weights))
    weights <- stats::setNames(rep(1, length(obs)), names(obs))
  weights <- weights[names(obs)]
  weights[is.na(weights)] <- 1

  ## Default smoothness: ensure all three are present.
  smoothness <- modifyList(list(i = 1, r = 1, f = 1), as.list(smoothness))

  if (diff_order < 0 || diff_order > 4 || diff_order != round(diff_order))
    stop("`diff_order` must be a small non-negative integer.",
         call. = FALSE)

  eps <- 1e-9

  ## ------- starting values -------------------------------------------------
  if (warm_start) {
    s_simplex <- solve_dismod_simplex(
      age = age, observed = obs, weights = weights,
      m_all = m_all, p_init = p_init, population = population,
      starts = starts)
    init_i <- s_simplex$age_table$incidence_hazard
    init_r <- s_simplex$age_table$remission_hazard
    init_f <- s_simplex$age_table$excess_mortality
  } else if (is.matrix(starts)) {
    if (!all(dim(starts) == c(3, n)))
      stop("`starts` matrix must be 3 x n_age.", call. = FALSE)
    init_i <- starts[1, ]; init_r <- starts[2, ]; init_f <- starts[3, ]
  } else {
    init_i <- rep(starts$i0, n)
    init_r <- rep(starts$r0, n)
    init_f <- rep(starts$f0, n)
  }
  ## guard against zeros so log-space starts are finite.
  init_i <- pmax(init_i, 1e-6)
  init_r <- pmax(init_r, 1e-6)
  init_f <- pmax(init_f, 1e-6)
  theta0 <- c(log(init_i + eps), log(init_r + eps), log(init_f + eps))

  ## ------- count data residuals to scale the penalty ----------------------
  n_resid <- 0
  for (q in names(obs))
    n_resid <- n_resid + sum(!is.na(obs[[q]][seq_len(n - 1L)]))
  if (n_resid == 0)
    stop("No non-NA observed values in the first n-1 age groups.",
         call. = FALSE)

  ## ------- loss function --------------------------------------------------
  loss <- function(theta) {
    pars <- pmax(exp(theta) - eps, 0)
    i_v <- pars[seq_len(n)]
    r_v <- pars[seq_len(n) + n]
    f_v <- pars[seq_len(n) + 2L * n]

    S <- numeric(n); C <- numeric(n)
    S[1L] <- (1 - p_init) * population
    C[1L] <-      p_init  * population

    L_data <- 0
    for (k in seq_len(n - 1L)) {
      h <- age[k + 1L] - age[k]
      step <- propagate_interval(c(S[k], C[k]), i_v[k], r_v[k], f_v[k],
                                 m = 0, h = h)
      S[k + 1L] <- step$state_end[1L]
      C[k + 1L] <- step$state_end[2L]
      py <- max(0.5 * h * (S[k] + S[k + 1L] + C[k] + C[k + 1L]),
                .Machine$double.eps)
      pred <- list(
        i                 = i_v[k],
        r                 = r_v[k],
        f                 = f_v[k],
        prevalence        = 0.5 * (C[k] + C[k + 1L]) * h / py,
        disease_mortality = step$deaths_excess / py
      )
      for (q in names(obs)) {
        ov <- obs[[q]][k]
        if (is.na(ov)) next
        scale <- max(abs(ov), 1e-6)
        L_data <- L_data + weights[[q]] *
                            ((pred[[q]] - ov) / scale)^2
      }
    }

    ## smoothness penalties on the log-scale parameter trajectories.
    log_i <- theta[seq_len(n)]
    log_r <- theta[seq_len(n) + n]
    log_f <- theta[seq_len(n) + 2L * n]
    L_smooth <- 0
    if (diff_order > 0L && n > diff_order) {
      L_smooth <- (smoothness$i *
                     sum(diff(log_i, differences = diff_order)^2) +
                   smoothness$r *
                     sum(diff(log_r, differences = diff_order)^2) +
                   smoothness$f *
                     sum(diff(log_f, differences = diff_order)^2)) *
                  n_resid
    }
    L_data + L_smooth
  }

  ## ------- optimise --------------------------------------------------------
  if (is.null(control)) {
    control <- if (method == "L-BFGS-B")
                 list(maxit = 5000, factr = 1e7)
               else list(maxit = 20000, reltol = 1e-9)
  }
  opt <- if (method == "L-BFGS-B") {
    stats::optim(par = theta0, fn = loss, method = "L-BFGS-B",
                 lower = log(eps),     # rate >= 0
                 upper = log(10 + eps),  # rate <= 10 / py
                 control = control)
  } else {
    stats::optim(par = theta0, fn = loss, method = "Nelder-Mead",
                 control = control)
  }

  pars <- pmax(exp(opt$par) - eps, 0)
  est_i <- pars[seq_len(n)]
  est_r <- pars[seq_len(n) + n]
  est_f <- pars[seq_len(n) + 2L * n]

  ## ------- build standard fit object ---------------------------------------
  if (is.null(m_all)) {
    inp <- dismod_inputs(age = age, i = est_i, r = est_r, f = est_f,
                         m = rep(0, n),
                         p_init = p_init, population = population)
  } else {
    inp <- dismod_inputs(age = age, i = est_i, r = est_r, f = est_f,
                         m_all = m_all,
                         p_init = p_init, population = population)
  }
  fit <- solve_dismod(inp, compute_duration = !is.null(m_all))
  fit$method     <- "barendregt_2003_joint"
  fit$smoothness <- smoothness
  fit$diff_order <- diff_order
  fit$loss       <- opt$value
  fit$convergence <- opt$convergence
  fit
}
