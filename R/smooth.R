## ---------------------------------------------------------------------------
## smooth.R
##
## Input smoothing / interpolation / curve-fitting utilities, written to
## base R (no tidyverse) per project convention.
##
## DisMod II offers these adjustment actions (DisModII.chm helpfile):
##
##   * Interpolation: piecewise linear, polynomial, cubic spline.
##   * Fit math curve: polynomial (orders 1-9) plus other parametric forms.
##   * Fit age pattern: import a stored shape and rescale.
##   * Smooth: moving average (the only smoothing routine implemented in
##     DisMod II itself).
##   * Manual adjust: drag points by hand.
##
## We replicate the DisMod II options *and* extend with modern alternatives
## (cubic smoothing spline, loess, four-parameter logistic / sigmoid,
## rise-to-asymptote exponential, monotone) that are well-suited to
## age-specific epidemiological inputs. Each method is wrapped in an
## optional link function (identity / log / logit) so non-negativity and
## [0,1] domains are preserved.
##
## References
##   Barendregt JJ et al. 2003 (computational basis of DisMod II).
##   DisModII.chm helpfile, 2001 (WHO).
## ---------------------------------------------------------------------------

#' Smooth, interpolate, or fit a curve to a noisy age-specific input
#'
#' Applies one of several standard smoothers, interpolators, or parametric
#' curves to age-specific values and returns both the fitted values at the
#' input ages and a prediction function for arbitrary new ages. Designed
#' for pre-conditioning observed data before passing it to
#' \code{\link{solve_dismod_simplex}} or \code{\link{solve_dismod_inverse}}.
#'
#' @param age Numeric vector of ages (years).
#' @param y Numeric vector of observed values, same length as \code{age}.
#'   May contain \code{NA}; \code{NA}s are dropped before fitting and
#'   the corresponding positions in the returned \code{$fitted} vector
#'   are also \code{NA}.
#' @param method One of:
#'   \describe{
#'     \item{\code{"linear"}}{Piecewise-linear interpolation
#'           (\code{\link[stats]{approxfun}}). DisMod II "Interpolation:
#'           piecewise linear".}
#'     \item{\code{"polynomial"}}{Global polynomial fit of order
#'           \code{degree} via \code{\link[stats]{lm}}. DisMod II
#'           "Fit math curve: polynomial".}
#'     \item{\code{"cubic_spline"}}{Cubic-spline interpolation through
#'           the points (\code{\link[stats]{splinefun}}). DisMod II
#'           "Interpolation: cubic spline".}
#'     \item{\code{"spline"}}{Cubic smoothing spline
#'           (\code{\link[stats]{smooth.spline}}). Default for general
#'           use; does not pass through every point.}
#'     \item{\code{"loess"}}{Locally-weighted polynomial regression
#'           (\code{\link[stats]{loess}}).}
#'     \item{\code{"sigmoid"}}{Four-parameter logistic curve fitted by
#'           \code{\link[stats]{nls}}.}
#'     \item{\code{"exponential"}}{Rise-to-asymptote exponential
#'           \eqn{y = L (1 - \exp(-k (a - a_0)))} fitted by
#'           \code{\link[stats]{nls}}.}
#'     \item{\code{"moving_average"}}{Centred moving average with window
#'           \code{period} years on each side. The only smoothing
#'           routine implemented in DisMod II itself (DisModII.chm).}
#'     \item{\code{"monotone"}}{Isotonic regression
#'           (\code{\link[stats]{isoreg}}) plus a light spline to remove
#'           step-function artefacts.}
#'   }
#' @param link One of \code{"identity"} (default), \code{"log"}, or
#'   \code{"logit"}. Determines the scale on which fitting is performed:
#'   \itemize{
#'     \item \code{"identity"} -- fit raw \code{y};
#'     \item \code{"log"} -- fit \code{log(y + offset)} and exponentiate
#'           back; preserves non-negativity (use for hazards);
#'     \item \code{"logit"} -- fit \code{logit(y)} and inverse-logit back;
#'           preserves \eqn{(0,1)} bounds (use for prevalence).
#'   }
#' @param degree Integer, polynomial order for \code{method = "polynomial"};
#'   default 3. DisMod II allows 1-9.
#' @param df Effective degrees of freedom for \code{method = "spline"} or
#'   \code{method = "monotone"}. Default heuristic
#'   \code{min(length(age) / 2, 8)}.
#' @param span Span for \code{method = "loess"}; default 0.75.
#' @param period Half-window in years for
#'   \code{method = "moving_average"}; default 5. The moving-average
#'   window covers \code{age - period} to \code{age + period}.
#' @param offset Tiny additive offset used with \code{link = "log"} to
#'   admit zero values; default 1e-9.
#' @param start Optional named list of starting values for parametric
#'   methods (\code{"sigmoid"}, \code{"exponential"}). Sensible defaults
#'   are chosen from the data when not supplied.
#' @param ... Additional arguments passed to the underlying smoother.
#'
#' @return An object of class \code{"dismod_smooth"} -- a list with
#'   elements \code{fitted}, \code{predict}, \code{params}, \code{method},
#'   \code{link}, and \code{call}.
#'
#' @details
#' Domain constraints: \code{link} should match the quantity being
#' smoothed. For incidence / remission / mortality / case fatality
#' (non-negative) use \code{link = "log"}; for prevalence (in
#' \eqn{[0,1]}) use \code{link = "logit"}. With
#' \code{link = "identity"} the output may go negative; the caller is
#' expected to clamp.
#'
#' \strong{Linear interpolation.} Replicates the DisMod II piecewise-
#' linear option. Predictions outside the observed age range are
#' flat-extended.
#'
#' \strong{Polynomial.} Global fit of an order-\code{degree} polynomial.
#' Useful when the underlying age curve is genuinely smooth; prone to
#' Runge oscillations at the edges for high \code{degree}.
#'
#' \strong{Cubic spline interpolation.} A natural cubic spline that
#' passes through every data point. Differs from \code{"spline"}
#' (smoothing) which trades off fidelity for smoothness.
#'
#' \strong{Smoothing spline.} Cubic spline regularised by an
#' integrated-squared-second-derivative penalty;
#' \code{\link[stats]{smooth.spline}}.
#'
#' \strong{Sigmoid.} Four-parameter logistic
#' \deqn{y(a) = d + (L - d) / (1 + \exp(-k (a - a_0)))}
#' suitable for chronic-disease prevalence rising from baseline \eqn{d}
#' to plateau \eqn{L}.
#'
#' \strong{Exponential rise-to-asymptote.}
#' \deqn{y(a) = L (1 - \exp(-k (a - a_0)))} clipped at zero for
#' \eqn{a < a_0}.
#'
#' \strong{Moving average.} Centred mean of values whose ages lie within
#' \eqn{[a - period, a + period]}. Replicates DisMod II's only smoothing
#' routine (with the \code{period} option configurable per the help).
#'
#' \strong{Monotone.} Isotonic regression (non-decreasing) followed by a
#' light cubic-spline pass.
#'
#' @examples
#' set.seed(1)
#' age <- seq(0, 95, by = 5)
#' truth <- 0.05 / (1 + exp(-0.15 * (age - 60)))
#' obs   <- pmax(truth + rnorm(length(age), 0, 0.005), 0)
#' fit_sp  <- dismod_smooth(age, obs, method = "spline",  link = "log")
#' fit_sig <- dismod_smooth(age, obs, method = "sigmoid")
#' fit_ma  <- dismod_smooth(age, obs, method = "moving_average", period = 10)
#' \dontrun{
#'   plot(age, obs); lines(age, fit_sp$fitted, col = "blue")
#'   lines(age, fit_sig$fitted, col = "red")
#'   lines(age, fit_ma$fitted, col = "darkgreen")
#' }
#' @importFrom stats smooth.spline loess loess.control nls
#'   coef predict isoreg approxfun splinefun setNames lm poly
#' @export
dismod_smooth <- function(age, y,
                          method = c("spline", "linear", "polynomial",
                                     "cubic_spline", "loess",
                                     "sigmoid", "exponential",
                                     "moving_average", "monotone"),
                          link   = c("identity", "log", "logit"),
                          degree = 3L,
                          df     = NULL,
                          span   = 0.75,
                          period = 5,
                          offset = 1e-9,
                          start  = NULL,
                          ...) {

  method <- match.arg(method)
  link   <- match.arg(link)

  if (length(age) != length(y))
    stop("`age` and `y` must have the same length.", call. = FALSE)
  if (any(!is.finite(age)))
    stop("`age` must be finite.", call. = FALSE)
  if (length(age) < 3L)
    stop("Need at least three points to smooth.", call. = FALSE)

  ## Drop NAs but remember positions so we can return NA for them.
  ok    <- !is.na(y)
  age_f <- age[ok]; y_f <- y[ok]
  if (length(age_f) < 3L)
    stop("Fewer than three non-NA points after NA removal.", call. = FALSE)

  ## Link forward / inverse transforms.
  link_fn <- switch(
    link,
    identity = list(fwd = function(z) z,                inv = function(z) z),
    log      = list(fwd = function(z) log(z + offset),
                    inv = function(z) pmax(exp(z) - offset, 0)),
    logit    = list(
      fwd = function(z) {
        z <- pmin(pmax(z, 1e-12), 1 - 1e-12)
        log(z / (1 - z))
      },
      inv = function(z) 1 / (1 + exp(-z)))
  )
  yL <- link_fn$fwd(y_f)

  ## Each branch builds a `predict_link` that maps new_age to the
  ## link-scale prediction; the response-scale prediction follows by
  ## link_fn$inv().

  if (method == "linear") {
    fn <- stats::approxfun(age_f, yL, method = "linear",
                           rule = 2, ties = "ordered")
    predict_link <- function(new_age) fn(new_age)
    params <- NULL

  } else if (method == "polynomial") {
    if (!is.numeric(degree) || degree < 1 || degree > 9 ||
        degree != round(degree))
      stop("`degree` must be an integer in 1:9 (DisMod II range).",
           call. = FALSE)
    df_lm <- data.frame(a = age_f, y = yL)
    fit <- stats::lm(y ~ stats::poly(a, degree = degree, raw = TRUE),
                     data = df_lm)
    predict_link <- function(new_age)
      as.numeric(stats::predict(fit,
                                newdata = data.frame(a = new_age)))
    params <- stats::coef(fit)

  } else if (method == "cubic_spline") {
    fn <- stats::splinefun(age_f, yL, method = "natural")
    predict_link <- function(new_age) fn(new_age)
    params <- NULL

  } else if (method == "spline") {
    df_use <- if (is.null(df)) min(length(age_f) / 2, 8) else df
    fit <- stats::smooth.spline(age_f, yL, df = df_use, ...)
    predict_link <- function(new_age)
      stats::predict(fit, new_age)$y
    params <- NULL

  } else if (method == "loess") {
    fit <- stats::loess(yL ~ age_f, span = span,
                        control = stats::loess.control(surface = "direct"),
                        ...)
    predict_link <- function(new_age)
      as.numeric(stats::predict(fit,
                                newdata = data.frame(age_f = new_age)))
    params <- NULL

  } else if (method == "sigmoid") {
    if (is.null(start)) {
      d0  <- min(yL); L0 <- max(yL)
      a00 <- age_f[which.min(abs(yL - (d0 + L0) / 2))]
      k0  <- 4 / max(diff(range(age_f)), 1)
      start <- list(d = d0, L = L0, k = k0, a0 = a00)
    }
    fit <- tryCatch(
      stats::nls(yL ~ d + (L - d) / (1 + exp(-k * (age_f - a0))),
                 start = start, ...),
      error = function(e)
        stop("sigmoid fit failed: ", conditionMessage(e), call. = FALSE))
    cf <- stats::coef(fit)
    predict_link <- function(new_age)
      cf["d"] + (cf["L"] - cf["d"]) /
                (1 + exp(-cf["k"] * (new_age - cf["a0"])))
    params <- cf

  } else if (method == "exponential") {
    if (is.null(start)) {
      L0  <- max(yL); a00 <- min(age_f); k0 <- 0.05
      start <- list(L = L0, k = k0, a0 = a00)
    }
    fit <- tryCatch(
      stats::nls(yL ~ L * (1 - exp(-k * pmax(age_f - a0, 0))),
                 start = start, ...),
      error = function(e)
        stop("exponential fit failed: ", conditionMessage(e),
             call. = FALSE))
    cf <- stats::coef(fit)
    predict_link <- function(new_age)
      cf["L"] * (1 - exp(-cf["k"] * pmax(new_age - cf["a0"], 0)))
    params <- cf

  } else if (method == "moving_average") {
    ## DisMod II's only smoothing routine. Centred mean of points whose
    ## ages lie within (a - period, a + period). Period configurable per
    ## the helpfile.
    if (period <= 0) stop("`period` must be positive.", call. = FALSE)
    predict_link <- function(new_age) {
      vapply(new_age, function(a) {
        in_window <- abs(age_f - a) <= period
        if (!any(in_window)) {
          ## Fall back to the nearest point if none in window.
          yL[which.min(abs(age_f - a))]
        } else {
          mean(yL[in_window])
        }
      }, numeric(1))
    }
    params <- NULL

  } else if (method == "monotone") {
    iso <- stats::isoreg(age_f, yL)
    df_use <- if (is.null(df)) min(length(age_f) / 2, 8) else df
    sm  <- stats::smooth.spline(age_f, iso$yf, df = df_use)
    predict_link <- function(new_age) {
      pred <- stats::predict(sm, new_age)$y
      o   <- order(new_age)
      pred[o] <- cummax(pred[o])
      pred
    }
    params <- NULL
  }

  ## Build response-scale fitted values for the input ages, with NAs
  ## reinstated where the original y was NA.
  fitted_full <- rep(NA_real_, length(age))
  fitted_full[ok] <- link_fn$inv(predict_link(age_f))

  predict_response <- function(new_age) link_fn$inv(predict_link(new_age))

  structure(
    list(fitted  = fitted_full,
         predict = predict_response,
         params  = params,
         method  = method,
         link    = link,
         call    = match.call()),
    class = "dismod_smooth"
  )
}


#' @export
print.dismod_smooth <- function(x, ...) {
  cat("<dismod_smooth: method =", x$method,
      ", link =", x$link, ">\n", sep = "")
  if (!is.null(x$params)) {
    cat("Fitted parameters:\n")
    print(signif(x$params, 4))
  }
  invisible(x)
}


#' Smooth a list of DisMod input quantities
#'
#' Convenience wrapper that applies \code{\link{dismod_smooth}} to each
#' element of a named list of observed age-specific quantities, choosing
#' a sensible link function per quantity (\code{logit} for prevalence,
#' \code{log} for hazards), and returning a list of the same shape with
#' smoothed values in place of the originals.
#'
#' @param observed Named list of numeric vectors. Names should be a
#'   subset of \code{c("i", "r", "f", "prevalence", "disease_mortality")}.
#' @param age Numeric vector of ages, length matching every element of
#'   \code{observed}.
#' @param methods Either a single string (applied to every quantity) or a
#'   named list with one method name per element of \code{observed}.
#'   Default \code{"spline"}.
#' @param ... Additional arguments forwarded to \code{\link{dismod_smooth}}.
#'
#' @return A list of the same structure as \code{observed}, with each
#'   numeric vector replaced by its smoothed version.
#'
#' @examples
#' as_male <- example_asthma("male")
#' obs_smooth <- smooth_dismod_inputs(
#'   list(prevalence        = as_male$observed$prevalence,
#'        r                 = as_male$observed$remission,
#'        disease_mortality = as_male$observed$mortality),
#'   age = as_male$inputs$age,
#'   methods = "spline"
#' )
#' @export
smooth_dismod_inputs <- function(observed, age,
                                 methods = "spline", ...) {

  if (!is.list(observed) || is.null(names(observed)))
    stop("`observed` must be a named list.", call. = FALSE)
  if (length(methods) == 1L && is.character(methods))
    methods <- stats::setNames(rep(list(methods), length(observed)),
                               names(observed))
  if (!is.list(methods))
    stop("`methods` must be a single string or a named list.",
         call. = FALSE)

  default_link <- function(name)
    if (name == "prevalence") "logit" else "log"

  out <- observed
  for (q in names(observed)) {
    chosen <- methods[[q]] %||% "spline"
    sm <- tryCatch(
      dismod_smooth(age, observed[[q]],
                    method = chosen,
                    link   = default_link(q),
                    ...),
      error = function(e) {
        warning(sprintf(
          "Smoothing '%s' for '%s' failed (%s); falling back to spline.",
          chosen, q, conditionMessage(e)),
          call. = FALSE)
        dismod_smooth(age, observed[[q]], method = "spline",
                      link = default_link(q))
      })
    out[[q]] <- sm$fitted
  }
  out
}
