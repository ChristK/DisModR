## ---------------------------------------------------------------------------
## utils.R
##
## Internal helpers: input validation, age-grid construction and tibble-like
## row-binding without taking a hard tibble dependency.
## ---------------------------------------------------------------------------

#' Construct a validated DisMod input set
#'
#' Bundles age-specific incidence, remission, excess mortality and
#' background mortality (or all-cause mortality) into a single object
#' suitable for \code{\link{solve_dismod}}.  Performs input validation,
#' checks the age grid is monotone-increasing, and recycles scalar inputs
#' to the length of the age grid.
#'
#' @param age Numeric vector of left-edge ages of each age interval, in years.
#'   Must be strictly increasing. Typical values are
#'   \code{c(0, 1, seq(5, 95, by = 5))} for 5-year age groups with a 0--1
#'   infant band, or \code{0:99} for single-year ages.
#' @param i,r,f Numeric vectors of incidence, remission, and excess-mortality
#'   hazards (per person-year) per age group; or scalars to be recycled.
#' @param m Numeric vector of background (non-disease) mortality hazard per
#'   age group, or \code{NULL} if you supply \code{m_all} instead.
#' @param m_all Numeric vector of all-cause mortality hazard for the total
#'   population per age group, or \code{NULL} if you supply \code{m}.
#'   Exactly one of \code{m} and \code{m_all} must be supplied.
#' @param p_init Optional starting prevalence at the youngest age. Defaults
#'   to 0 (the cohort enters fully healthy at the lowest age).  Set to a
#'   non-zero value to model congenital prevalence.
#' @param population Optional numeric of population size at age 0, used only
#'   to scale incident-case and death counts; defaults to 100,000.
#'
#' @return An object of class \code{"dismod_inputs"} (a list).
#'
#' @details
#' If \code{m_all} is supplied instead of \code{m}, the package will derive
#' \code{m} internally during the forward solve using
#' \eqn{m = m\_all - p f}, where \eqn{p} is the prevalence at that age.
#' Because \eqn{p} is itself an output of the model, this introduces a
#' self-consistent fixed-point step within each age interval; see
#' \code{\link{solve_dismod}}.
#'
#' @examples
#' inp <- dismod_inputs(
#'   age   = seq(0, 95, by = 5),
#'   i     = c(rep(0, 8), seq(0.001, 0.05, length.out = 12)),
#'   r     = 0,
#'   f     = c(rep(0, 8), seq(0.01, 0.20, length.out = 12)),
#'   m     = c(0.005, rep(0.001, 7), seq(0.002, 0.30, length.out = 12))
#' )
#' inp
#'
#' @export
dismod_inputs <- function(age, i, r = 0, f = 0, m = NULL, m_all = NULL,
                          p_init = 0, population = 1e5) {

  if (!is.numeric(age) || length(age) < 2L)
    stop("`age` must be a numeric vector of length >= 2.", call. = FALSE)
  if (any(diff(age) <= 0))
    stop("`age` must be strictly increasing.", call. = FALSE)
  if (any(age < 0))
    stop("`age` must be non-negative.", call. = FALSE)

  n <- length(age)

  if (is.null(m) == is.null(m_all))
    stop("Supply exactly one of `m` (background mortality) or `m_all` ",
         "(all-cause mortality).", call. = FALSE)

  recycle <- function(x, name) {
    if (length(x) == 1L) x <- rep(x, n)
    if (length(x) != n)
      stop(sprintf("`%s` has length %d but `age` has length %d.",
                   name, length(x), n), call. = FALSE)
    if (any(!is.finite(x))) stop(sprintf("`%s` contains non-finite values.",
                                         name), call. = FALSE)
    if (any(x < 0)) stop(sprintf("`%s` contains negative values.", name),
                         call. = FALSE)
    x
  }
  i <- recycle(i, "i")
  r <- recycle(r, "r")
  f <- recycle(f, "f")
  if (!is.null(m))     m     <- recycle(m,     "m")
  if (!is.null(m_all)) m_all <- recycle(m_all, "m_all")

  if (length(p_init) != 1L || !is.finite(p_init) ||
      p_init < 0 || p_init >= 1)
    stop("`p_init` must be a single number in [0, 1).", call. = FALSE)
  if (length(population) != 1L || population <= 0)
    stop("`population` must be a positive scalar.", call. = FALSE)

  structure(
    list(age        = age,
         i          = i,
         r          = r,
         f          = f,
         m          = m,
         m_all      = m_all,
         p_init     = p_init,
         population = population),
    class = "dismod_inputs"
  )
}


#' @export
print.dismod_inputs <- function(x, ...) {
  cat("<DisModR inputs:",
      length(x$age), "age groups,",
      sprintf("%g--%g years", min(x$age), max(x$age)),
      ">\n", sep = " ")
  cat("Mortality input:",
      if (!is.null(x$m)) "background m" else "all-cause m_all", "\n")
  cat("Initial prevalence p(", x$age[1], ") =", x$p_init, "\n")
  invisible(x)
}


## Internal: convert the all-cause mortality of the total population (m_all)
## into the background mortality of the healthy compartment (m), given a
## current prevalence and excess mortality.  The standard identity
##     m_all = (1-p) m + p (m + f) = m + p f
## gives  m = m_all - p f.  We clamp at zero to guard against tiny numerical
## inconsistencies when m_all and (p, f) come from independent sources.
.derive_m <- function(m_all, p, f) {
  pmax(m_all - p * f, 0)
}
