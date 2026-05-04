## ---------------------------------------------------------------------------
## equilibrium.R
##
## Analytical age-interval propagation of the three-state DisMod II model
## (Barendregt et al., 2003, Population Health Metrics 1:4).
##
## Within an age interval (a, a+h) the rates i, r, f, m are treated as
## piecewise-constant and the linear ODE system
##
##     d/da [S; C] = A [S; C],     A = [[-(i+m), r], [i, -(r+f+m)]]
##
## has the exact solution [S(a+h); C(a+h)] = exp(A h) [S(a); C(a)].
## A 2x2 matrix exponential admits a closed form via spectral decomposition,
## which we use here to avoid any numerical ODE integration.
##
## Notation (paper -> code):
##   x(a) = S(a)   number healthy at age a
##   y(a) = C(a)   number diseased at age a
##   i, r, f, m    instantaneous hazards (per person-year)
##
## All comments below cite the paper section that motivates each block.
## ---------------------------------------------------------------------------

#' Eigenvalues of the DisMod II transition matrix
#'
#' Returns the two eigenvalues \eqn{\lambda_1, \lambda_2} of
#' \deqn{A = \begin{pmatrix} -(i+m) & r \\ i & -(r+f+m) \end{pmatrix}.}
#' Both are real and non-positive when all rates are non-negative.
#'
#' @param i,r,f,m Non-negative scalars: incidence, remission, excess mortality,
#'   background mortality (all in per person-year).
#'
#' @return A length-2 numeric vector \code{c(lambda1, lambda2)} with
#'   \code{lambda1 >= lambda2} (i.e. the larger / less-negative root first).
#'
#' @details
#' From \eqn{trace(A) = -(i + r + f + 2m)} and
#' \eqn{det(A) = m^2 + m(i + r + f) + i f}, the discriminant simplifies to
#' \eqn{\Delta = (i + r + f)^2 - 4 i f}, which is always \eqn{\ge 0}
#' (Cauchy-Schwarz on \eqn{(i+r+f)} vs. \eqn{2\sqrt{if}}). The eigenvalues are
#' therefore \eqn{\lambda_{1,2} = (-(i+r+f+2m) \pm \sqrt{\Delta}) / 2}.
#'
#' @keywords internal
.dismod_eigen <- function(i, r, f, m) {
  ## paper Section 3 ("Mathematical formulation"): the system is linear with
  ## age-constant coefficients within each interval, so eigenvalues exist.
  trace <- -(i + r + f + 2 * m)
  disc  <- (i + r + f)^2 - 4 * i * f          # always >= 0
  if (disc < 0 && disc > -1e-12) disc <- 0    # tidy numerical noise
  if (disc < 0) {
    stop("Negative discriminant in .dismod_eigen(); inputs must be ",
         "non-negative.", call. = FALSE)
  }
  sq <- sqrt(disc)
  c(lambda1 = (trace + sq) / 2,
    lambda2 = (trace - sq) / 2)
}


#' Propagate the S--C state across one age interval
#'
#' Closed-form analytical solution of the linear ODE system
#' \deqn{dS/da = -(i+m) S + r C, \quad dC/da = i S - (r+f+m) C}
#' over an age interval of length \code{h}, assuming the four rates
#' \code{i}, \code{r}, \code{f}, \code{m} are constant within the interval.
#'
#' @param state Numeric length-2 vector \code{c(S, C)} at the start of the
#'   interval.  Must have non-negative entries.
#' @param i,r,f,m Hazard rates, constant within the interval (per person-year).
#' @param h Length of the age interval (years). Must be positive.
#'
#' @return A list with elements
#'   \describe{
#'     \item{\code{state_end}}{Numeric \code{c(S, C)} at age + h.}
#'     \item{\code{integral}}{Numeric \code{c(S_int, C_int)} = the
#'           person-time spent in each compartment over the interval,
#'           \eqn{\int_0^h S(t) dt} and \eqn{\int_0^h C(t) dt}.}
#'     \item{\code{incident_cases}}{Number of new disease onsets in the
#'           interval, \eqn{\int_0^h i \cdot S(t) dt = i \cdot S\_int}.}
#'     \item{\code{deaths_total}}{Total deaths, \eqn{\int_0^h (m S + (m+f) C) dt
#'           = m S\_int + (m+f) C\_int}.}
#'     \item{\code{deaths_excess}}{Excess (disease-attributable) deaths,
#'           \eqn{\int_0^h f \cdot C(t) dt}.}
#'     \item{\code{matrix_exp}}{The \eqn{2 \times 2} transition matrix
#'           \eqn{\exp(A h)}, returned for inspection.}
#'   }
#'
#' @details
#' A 2x2 matrix exponential has the spectral form
#' \deqn{\exp(A h) = \frac{e^{\lambda_1 h}(A - \lambda_2 I) -
#'                          e^{\lambda_2 h}(A - \lambda_1 I)}{\lambda_1 - \lambda_2}}
#' when the eigenvalues differ.  We use this directly.  In the (vanishingly
#' rare) degenerate case \eqn{\lambda_1 = \lambda_2} we fall back to a
#' Taylor expansion of order four, which is exact to machine precision for
#' the small eigenvalue gaps that produce the degeneracy.
#'
#' For the time integrals we use \eqn{\int_0^h \exp(A t) dt = A^{-1}(\exp(A h)
#' - I)} when \eqn{A} is invertible (always true here, since \eqn{\det A > 0}
#' whenever \eqn{m > 0} or \eqn{i \cdot f > 0}); otherwise we integrate the
#' Taylor expansion.
#'
#' @seealso \code{\link{solve_dismod}} which calls this function across an
#'   age grid.
#'
#' @export
propagate_interval <- function(state, i, r, f, m, h) {
  stopifnot(length(state) == 2L, all(is.finite(state)),
            all(state >= -1e-12),
            length(h) == 1L, h > 0,
            all(is.finite(c(i, r, f, m))),
            all(c(i, r, f, m) >= 0))
  state <- pmax(state, 0)            # clip tiny negative roundoff

  ## The 2x2 transition matrix per paper Section 3 (Eq. for the rate of change
  ## of x and y w.r.t. age):
  A <- matrix(c(-(i + m),   i,         #  a11, a21
                 r,        -(r + f + m)), #  a12, a22
              nrow = 2, byrow = FALSE)

  lam <- .dismod_eigen(i, r, f, m)
  l1 <- lam[1]; l2 <- lam[2]

  if (abs(l1 - l2) < 1e-10) {
    ## Degenerate case (e.g. all rates exactly zero). Use a 4th-order Taylor
    ## series exp(Ah) = I + Ah + (Ah)^2/2 + (Ah)^3/6 + (Ah)^4/24. With small
    ## Ah this is ample.
    Ah <- A * h
    M  <- diag(2) + Ah + (Ah %*% Ah) / 2 +
          (Ah %*% Ah %*% Ah) / 6 +
          (Ah %*% Ah %*% Ah %*% Ah) / 24
    ## And likewise for the integral: int_0^h exp(At) dt =
    ## h*I + h^2/2*A + h^3/6*A^2 + h^4/24*A^3 + h^5/120*A^4
    A2 <- A %*% A
    A3 <- A2 %*% A
    A4 <- A3 %*% A
    Mint <- diag(2) * h +
            A  * h^2 / 2 +
            A2 * h^3 / 6 +
            A3 * h^4 / 24 +
            A4 * h^5 / 120
  } else {
    ## Spectral form of exp(Ah).
    e1 <- exp(l1 * h); e2 <- exp(l2 * h)
    I2 <- diag(2)
    M  <- (e1 * (A - l2 * I2) - e2 * (A - l1 * I2)) / (l1 - l2)

    ## Integral: int_0^h exp(At) dt = A^{-1} (M - I).
    ## A is invertible iff det(A) != 0; if not OR the system is
    ## numerically near-singular (which can happen during optimisation
    ## that pushes parameters to extreme values), fall back to Taylor.
    detA <- det(A)
    Mint <- if (abs(detA) < 1e-12) {
      A2 <- A %*% A
      diag(2) * h + A * h^2 / 2 + A2 * h^3 / 6
    } else {
      tryCatch(solve(A, M - diag(2)),
               error = function(e) {
                 A2 <- A %*% A
                 diag(2) * h + A * h^2 / 2 + A2 * h^3 / 6
               })
    }
  }

  state_end <- as.numeric(M %*% state)
  state_end <- pmax(state_end, 0)

  ## Compartment-time integrals: int_0^h S(t) dt = (Mint %*% state)[1] etc.
  comp_int <- as.numeric(Mint %*% state)
  S_int <- max(comp_int[1], 0)
  C_int <- max(comp_int[2], 0)

  ## Derived counts.
  incident_cases <- i * S_int
  deaths_excess  <- f * C_int
  deaths_total   <- m * S_int + (m + f) * C_int

  list(state_end      = c(S = state_end[1], C = state_end[2]),
       integral       = c(S_int = S_int, C_int = C_int),
       incident_cases = incident_cases,
       deaths_total   = deaths_total,
       deaths_excess  = deaths_excess,
       matrix_exp     = M)
}


#' Riccati equation for prevalence
#'
#' The prevalence \eqn{p(a) = C(a) / (S(a) + C(a))} satisfies a Riccati
#' equation that does not depend on background mortality \code{m}:
#' \deqn{\frac{dp}{da} = i (1 - p) - (r + f) p + f p^2.}
#' This convenience function returns \eqn{dp/da} given \eqn{p, i, r, f}.
#' It is used both in tests and in the inverse solver.
#'
#' @param p Prevalence, scalar in [0, 1].
#' @param i,r,f Hazards (per person-year).
#' @return Numeric scalar \eqn{dp/da}.
#' @export
prevalence_riccati <- function(p, i, r, f) {
  i * (1 - p) - (r + f) * p + f * p^2
}
