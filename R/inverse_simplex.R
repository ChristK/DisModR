## ---------------------------------------------------------------------------
## inverse_simplex.R
##
## The "downhill simplex" inverse procedure described in Barendregt et al.
## (2003, page 5, "Input variables"). For each age group we have observed
## values of some subset of (i, r, f, prevalence p, disease mortality b)
## and we choose the three transition hazards (i, r, f) that minimise a
## weighted loss against the observed inputs. Starting at the lowest age
## group, we solve sequentially upward, carrying the cohort state from
## the previous interval.
##
## We use stats::optim() with method = "Nelder-Mead", which IS the
## downhill simplex algorithm of Nelder & Mead (1965), as referenced by
## the paper via Press et al.'s Numerical Recipes.
##
## To enforce non-negativity of (i, r, f) we work in log-space:
##   theta = log(i + epsilon),  log(r + epsilon),  log(f + epsilon).
## Tiny epsilon (1e-9) lets the optimiser explore zero hazards.
## ---------------------------------------------------------------------------

#' Downhill-simplex inverse solver (paper's full method)
#'
#' For each age group, choose the three transition hazards
#' \eqn{(i, r, f)} that best reproduce a set of user-supplied observed
#' quantities, by Nelder-Mead optimisation of a weighted sum-of-squares
#' loss. This is the inverse method described in section "Input variables"
#' of Barendregt et al. (2003).
#'
#' @param age Numeric vector of age-group left edges.
#' @param observed A data frame or list with optional named columns/elements:
#'   \code{i}, \code{r}, \code{f}, \code{prevalence}, \code{disease_mortality}.
#'   Each is a numeric vector of length \code{length(age)} (or NA when not
#'   observed at that age). The model output for each named quantity will
#'   be compared against its observed value.
#' @param weights Optional named numeric vector of relative weights, one
#'   per quantity. Defaults to 1 for each observed quantity.
#' @param m_all Numeric vector of all-cause mortality (per person-year)
#'   used to back-out background \code{m} for the duration calculation.
#'   May be \code{NULL}.
#' @param p_init Initial prevalence at the lowest age. Default 0 (paper).
#' @param population Cohort size at lowest age (only affects absolute counts).
#' @param starts Named list with starting values \code{i0}, \code{r0},
#'   \code{f0} for the optimiser; defaults are reasonable for typical
#'   chronic-disease epidemiology.
#' @param control List passed to \code{\link[stats]{optim}}.
#' @param smooth Optional pre-conditioning of the observed inputs via
#'   \code{\link{smooth_dismod_inputs}}. Either a single string giving
#'   the method (e.g. \code{"spline"}, \code{"moving_average"},
#'   \code{"sigmoid"}) applied to every quantity in \code{observed}, or a
#'   named list with one method per quantity. \code{NULL} (the default)
#'   skips smoothing and uses the raw inputs, matching the behaviour of
#'   the previous version. Smoothing replicates DisMod II's "Adjust input"
#'   step (\code{Adjust input -> Smooth / Fit math curve / Interpolation}
#'   in the original GUI).
#' @param smooth_args List of additional arguments forwarded to
#'   \code{\link{dismod_smooth}} (e.g. \code{df = 6}, \code{period = 10},
#'   \code{degree = 4}). Applied uniformly across the smoothed quantities.
#'
#' @return A \code{dismod_fit} object whose \code{$age_table} contains the
#'   best-fit \code{i, r, f} alongside model outputs for every quantity.
#'   The data frame additionally carries \code{*_observed} and
#'   \code{loss_at_optimum} columns so the analyst can see the goodness of
#'   fit per age group.
#'
#' @details
#' The loss for an age group is
#' \deqn{L = \sum_q w_q \, (\hat{q} - q_{obs})^2 / scale_q^2}
#' where \eqn{q_{obs}} is the observed value, \eqn{\hat{q}} the model
#' output for the candidate \eqn{(i, r, f)}, and \eqn{scale_q} the
#' (positive) observed value clipped at a small floor to avoid division
#' by zero. Setting \code{weights} larger for a quantity tells the
#' optimiser to track that quantity more closely (the paper's
#' "input variable with a higher weight will remain closer to the
#' original value").
#'
#' Starting at the youngest age, the routine solves one age group at a
#' time, propagating the resulting cohort state forward to seed the next
#' age group. This is the same sequential procedure described in the
#' paper.
#'
#' @examples
#' \dontrun{
#' as <- example_asthma("male")
#' fit <- solve_dismod_simplex(
#'   age = as$inputs$age,
#'   observed = list(
#'     prevalence        = as$observed$prevalence,
#'     r                 = as$observed$remission,
#'     disease_mortality = as$observed$mortality
#'   ),
#'   m_all = as$inputs$m_all
#' )
#' as.data.frame(fit)
#' }
#' @importFrom stats optim setNames
#' @importFrom data.table :=
#' @export
solve_dismod_simplex <- function(age, observed,
                                 weights = NULL,
                                 m_all = NULL,
                                 p_init = 0,
                                 population = 1000,
                                 starts = list(i0 = 0.01,
                                               r0 = 0.05,
                                               f0 = 0.001),
                                 control = list(reltol = 1e-9,
                                                maxit  = 500),
                                 smooth = NULL,
                                 smooth_args = list()) {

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

  ## Optional pre-smoothing of observed inputs (DisMod II "Adjust input"
  ## stage). The smoothed values become the targets that the simplex
  ## tries to match.
  smoothed <- NULL
  if (!is.null(smooth)) {
    smoothed <- do.call(smooth_dismod_inputs,
                        c(list(observed = obs, age = age,
                               methods = smooth),
                          smooth_args))
    obs <- smoothed
  }

  if (is.null(weights))
    weights <- setNames(rep(1, length(obs)), names(obs))
  weights <- weights[names(obs)]
  weights[is.na(weights)] <- 1

  S <- numeric(n); C <- numeric(n)
  S[1] <- (1 - p_init) * population
  C[1] <-      p_init  * population

  est_i <- numeric(n); est_r <- numeric(n); est_f <- numeric(n)
  loss_v <- numeric(n)
  eps <- 1e-9

  for (k in seq_len(n - 1L)) {
    h <- age[k + 1L] - age[k]

    ## Loss as a function of theta = log(c(i, r, f) + eps).
    loss <- function(theta) {
      pars <- pmax(exp(theta) - eps, 0)
      ik <- pars[1]; rk <- pars[2]; fk <- pars[3]
      step <- propagate_interval(c(S[k], C[k]), ik, rk, fk, m = 0, h = h)
      end  <- step$state_end
      pred <- list(
        i                 = ik,
        r                 = rk,
        f                 = fk,
        prevalence        = if (sum(end) > 0) {
                              0.5 * (C[k] + end[2]) / max(
                                0.5 * (S[k] + end[1] + C[k] + end[2]),
                                .Machine$double.eps)
                            } else 0,
        disease_mortality = step$deaths_excess /
                            max(0.5 * h *
                                (S[k] + end[1] + C[k] + end[2]),
                                .Machine$double.eps)
      )
      L <- 0
      for (q in names(obs)) {
        ov <- obs[[q]][k]
        if (is.na(ov)) next
        scale <- max(abs(ov), 1e-6)
        L <- L + weights[[q]] * ((pred[[q]] - ov) / scale)^2
      }
      L
    }

    theta0 <- log(c(starts$i0, starts$r0, starts$f0) + eps)
    opt    <- optim(par = theta0, fn = loss,
                    method = "Nelder-Mead",
                    control = control)
    pars   <- pmax(exp(opt$par) - eps, 0)

    est_i[k] <- pars[1]; est_r[k] <- pars[2]; est_f[k] <- pars[3]
    loss_v[k] <- opt$value

    step <- propagate_interval(c(S[k], C[k]),
                               est_i[k], est_r[k], est_f[k],
                               m = 0, h = h)
    S[k + 1L] <- step$state_end[1]
    C[k + 1L] <- step$state_end[2]

    ## Warm-start the next age group from the best fit at this age.
    starts$i0 <- max(est_i[k], 1e-6)
    starts$r0 <- max(est_r[k], 1e-6)
    starts$f0 <- max(est_f[k], 1e-6)
  }
  est_i[n] <- est_i[n - 1L]
  est_r[n] <- est_r[n - 1L]
  est_f[n] <- est_f[n - 1L]

  ## Rebuild a dismod_inputs to drive the standard forward solve. When
  ## the user did not supply mortality we plant m = 0 (faithful to the
  ## paper's two-step approach -- m only enters duration, which we then
  ## skip).
  if (is.null(m_all)) {
    inp <- dismod_inputs(
      age = age, i = est_i, r = est_r, f = est_f,
      m = rep(0, length(age)),
      p_init = p_init, population = population
    )
  } else {
    inp <- dismod_inputs(
      age = age, i = est_i, r = est_r, f = est_f,
      m_all = m_all, p_init = p_init, population = population
    )
  }
  fit <- solve_dismod(inp, compute_duration = !is.null(m_all))

  ## Append observed values and per-age loss for diagnostics. fit$age_table
  ## is a data.table, so we use `:=` for in-place column additions.
  for (q in names(obs)) {
    col <- paste0(q, "_observed")
    fit$age_table[, (col) := obs[[q]]]
  }
  ## Use the string form of `:=` so R CMD check doesn't flag
  ## `loss_at_optimum` as an undefined global.
  fit$age_table[, "loss_at_optimum" :=
                  c(loss_v[seq_len(n - 1L)], NA_real_)]
  fit$method <- "barendregt_2003_simplex"
  if (!is.null(smoothed)) fit$smoothed_inputs <- smoothed
  fit
}
