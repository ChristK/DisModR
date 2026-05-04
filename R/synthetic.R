## ---------------------------------------------------------------------------
## synthetic.R
##
## Synthetic ground-truth datasets for round-trip validation. Given fully-
## specified age-curves of incidence (i), remission (r), case fatality (f)
## and background mortality (m), we run solve_dismod() forward to obtain
## the corresponding prevalence and disease-specific mortality. The
## resulting object exposes both the inputs that produced the data and the
## "observed" quantities, so downstream tests can re-invert the data and
## compare what the inverse / simplex / joint solvers recover against the
## known truth.
##
## Two scenarios are provided:
##   * "general" - smooth age-curves with non-zero remission, useful for
##     stressing every term in the model.
##   * "chronic" - case fatality rises with age, remission identically
##     zero. Mirrors a typical chronic-disease pattern such as ischaemic
##     heart disease and exercises the r = 0 corner case.
## ---------------------------------------------------------------------------

#' Synthetic ground-truth dataset for validation
#'
#' Build a self-consistent dataset by specifying the four hazards
#' (incidence, remission, excess mortality, background mortality) on an
#' age grid and running the forward solver to compute the corresponding
#' prevalence and disease-specific mortality. The returned object is
#' suitable for round-trip validation of the inverse solvers in this
#' package.
#'
#' @param scenario Either \code{"general"} (default; non-zero remission) or
#'   \code{"chronic"} (\code{r = 0} everywhere; chronic-disease shape).
#' @param age Numeric age grid; default 5-year groups 0--95.
#' @param population Cohort size at age 0; default 1e5.
#' @param ... Optional named overrides for any of \code{i}, \code{r},
#'   \code{f}, or \code{m} -- numeric vectors matching the length of
#'   \code{age}, supplying user-defined hazards instead of the scenario
#'   defaults.
#'
#' @return A list of class \code{"dismod_synthetic"} with elements:
#'   \describe{
#'     \item{\code{age}}{Age grid.}
#'     \item{\code{truth}}{Named list of the ground-truth hazards
#'           (\code{i}, \code{r}, \code{f}, \code{m}).}
#'     \item{\code{observed}}{Named list of the model-derived quantities:
#'           \code{prevalence}, \code{disease_mortality},
#'           \code{all_cause_mortality}.}
#'     \item{\code{inputs}}{The \code{dismod_inputs} that generated the
#'           ground truth.}
#'     \item{\code{forward}}{The full \code{dismod_fit} produced by
#'           \code{\link{solve_dismod}} on those inputs.}
#'   }
#'
#' @examples
#' gt <- synthetic_dataset("general")
#' str(gt$truth)
#' head(as.data.frame(gt$forward)[, c("age", "prevalence",
#'                                    "disease_mortality")])
#' @export
synthetic_dataset <- function(scenario   = c("general", "chronic"),
                              age        = seq(0, 95, by = 5),
                              population = 1e5,
                              ...) {

  scenario <- match.arg(scenario)
  overrides <- list(...)
  bad <- setdiff(names(overrides), c("i", "r", "f", "m"))
  if (length(bad))
    stop("Unknown override names: ", paste(bad, collapse = ", "),
         call. = FALSE)

  ## Default hazard shapes per scenario. Both are smooth, monotone-ish
  ## age curves so the solvers are not stress-tested by abrupt jumps.
  default_curves <- switch(
    scenario,
    general = list(
      ## Bell-shaped incidence peaking around age 40-50; modest remission;
      ## case fatality rising with age; Gompertz-style mortality.
      i = 0.012 * exp(-0.5 * ((age - 45) / 25)^2) + 0.001,
      r = rep(0.05, length(age)),
      f = 0.001 + 0.0008 * pmax(age - 20, 0),
      m = 0.0005 * exp(0.085 * age)
    ),
    chronic = list(
      ## Chronic disease: incidence rising sharply with age, NO remission,
      ## case fatality rising steeply.
      i = 0.0001 * exp(0.07 * pmax(age - 25, 0)),
      r = rep(0, length(age)),
      f = 0.0005 * exp(0.06 * pmax(age - 30, 0)),
      m = 0.0005 * exp(0.085 * age)
    )
  )

  ## Apply user overrides.
  for (nm in names(overrides))
    default_curves[[nm]] <- overrides[[nm]]

  inp <- dismod_inputs(
    age = age,
    i   = default_curves$i,
    r   = default_curves$r,
    f   = default_curves$f,
    m   = default_curves$m,
    p_init     = 0,
    population = population
  )
  fit <- solve_dismod(inp, compute_duration = FALSE)

  observed <- list(
    prevalence          = fit$age_table$prevalence,
    disease_mortality   = fit$age_table$disease_mortality,
    all_cause_mortality = fit$age_table$all_cause_mortality
  )

  structure(
    list(age      = age,
         truth    = default_curves,
         observed = observed,
         inputs   = inp,
         forward  = fit,
         scenario = scenario),
    class = "dismod_synthetic"
  )
}


#' @export
print.dismod_synthetic <- function(x, ...) {
  cat("<dismod_synthetic: scenario =", x$scenario,
      ", n_age =", length(x$age),
      sprintf("(%g--%g years)>\n", min(x$age), max(x$age)))
  cat("Truth (per person-year):\n")
  cat(sprintf("  i: %.4f -- %.4f\n", min(x$truth$i), max(x$truth$i)))
  cat(sprintf("  r: %.4f -- %.4f\n", min(x$truth$r), max(x$truth$r)))
  cat(sprintf("  f: %.4f -- %.4f\n", min(x$truth$f), max(x$truth$f)))
  cat(sprintf("  m: %.4f -- %.4f\n", min(x$truth$m), max(x$truth$m)))
  cat(sprintf("Implied prevalence range: %.4f -- %.4f\n",
              min(x$observed$prevalence), max(x$observed$prevalence)))
  invisible(x)
}
