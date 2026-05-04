#' DisModR: a modern R port of DisMod II
#'
#' The \pkg{DisModR} package re-implements the three-state generic disease model
#' described by Barendregt and colleagues in 2003 (\doi{10.1186/1478-7954-1-4}),
#' which underpinned the original Microsoft Windows tool DisMod II distributed
#' by the World Health Organization for the Global Burden of Disease 2000 study.
#' The original tool is now effectively abandonware; this package is intended
#' to provide an open, scriptable, well-tested replacement that runs on every
#' platform \R supports.
#'
#' @section The model:
#' Population at age \eqn{a} is partitioned into three compartments:
#'   \itemize{
#'     \item \strong{S(a)} -- healthy / susceptible;
#'     \item \strong{C(a)} -- prevalent cases;
#'     \item \strong{D(a)} -- cumulative deaths.
#'   }
#' Five rates govern the flow between compartments, all interpreted as
#' instantaneous hazards (per person-year):
#'   \itemize{
#'     \item \strong{i} -- incidence (S \eqn{\to} C);
#'     \item \strong{r} -- remission (C \eqn{\to} S);
#'     \item \strong{f} -- excess mortality, sometimes called case-fatality
#'           rate, attributable to the disease (C \eqn{\to} D, additional to m);
#'     \item \strong{m} -- background (non-disease) mortality, applying equally
#'           to S and C (S \eqn{\to} D and C \eqn{\to} D);
#'     \item \strong{m_all} -- all-cause mortality of the total living
#'           population at age \eqn{a}, equal to m + p f where p = C/(S+C)
#'           is prevalence.
#'   }
#'
#' The state evolves according to the linear system
#' \deqn{\frac{dS}{da} = -(i + m) S + r C}{dS/da = -(i + m) S + r C}
#' \deqn{\frac{dC}{da} =  i S - (r + f + m) C}{dC/da =  i S - (r + f + m) C}
#' with cumulative deaths \eqn{D = \int (m S + (m+f) C) da}.
#'
#' Within an age interval where the four rates are treated as piecewise
#' constant, the system has a closed-form analytical solution involving a
#' 2 x 2 matrix exponential.  This is the computational kernel that DisMod II
#' uses, and is implemented in \code{\link{propagate_interval}}.
#'
#' @section Forward and inverse problems:
#' Three out of the seven quantities \eqn{(i, r, f, p, m, m\_all, RR)} are
#' typically sufficient to identify all the others (where \eqn{RR = 1 + f/m}
#' is the relative risk of death given disease).  The forward problem
#' (\code{\link{solve_dismod}}) takes age-specific i, r, f and either m or
#' m_all and propagates the cohort across age, returning all derived
#' quantities.  The inverse problem (\code{\link{solve_dismod_inverse}})
#' takes age-specific p plus any two of \{i, r, f\} and uses bisection to
#' recover the missing rate.
#'
#' @section Uncertainty:
#' \code{\link{dismod_uncertainty}} wraps the forward solver in a Monte-Carlo
#' loop that samples from user-supplied input distributions and returns
#' median + 95% uncertainty intervals on every output.
#'
#' @section Graphical interface:
#' \code{\link{run_dismod_app}} launches a Shiny application that mimics the
#' workflow of the original DisMod II GUI.
#'
#' @references
#'   Barendregt JJ, van Oortmarssen GJ, Vos T, Murray CJL.
#'   A generic model for the assessment of disease epidemiology: the
#'   computational basis of DisMod II. \emph{Population Health Metrics}.
#'   2003;1(1):4. \doi{10.1186/1478-7954-1-4}
#'
#' @keywords internal
"_PACKAGE"
