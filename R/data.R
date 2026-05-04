## ---------------------------------------------------------------------------
## data.R
##
## Example data loaders: example_asthma() reproduces Table 1 of Barendregt
## et al. 2003 (asthma, Victoria 1996); example_ihd() is a teaching dataset
## for ischaemic heart disease shape, useful for stress-testing the engine.
## ---------------------------------------------------------------------------

#' Asthma example data (Victoria 1996; Barendregt et al. 2003 Table 1)
#'
#' Returns the input data used by Barendregt and colleagues to illustrate
#' DisMod II in their 2003 paper: age- and sex-specific prevalence,
#' remission, and (excess, disease-specific) mortality for asthma in the
#' Australian state of Victoria, 1996. Rates are converted from per-1000
#' (the paper's reporting unit) to per-person-year (the package's internal
#' unit).
#'
#' @param sex Either \code{"male"} or \code{"female"}.
#' @param population Cohort size at age 0 used to scale absolute counts.
#'   Defaults to 1000, matching the paper.
#'
#' @return A list with two elements:
#'   \describe{
#'     \item{\code{inputs}}{A \code{\link{dismod_inputs}} object containing
#'           the published prevalence, remission and excess-mortality
#'           hazards as inputs (treated as known values; used by the
#'           inverse / simplex solvers to back-calculate the unknown
#'           incidence and case fatality).}
#'     \item{\code{observed}}{A data frame with the published age-specific
#'           prevalence, remission and mortality for direct comparison
#'           against model output in the validation vignette.}
#'   }
#'
#' @details
#' The paper reports in 5- and 10-year age groups with a final open-ended
#' 75+ band; we close the open band at 100 years. Within each age group the
#' rates are treated as constant (which is what DisMod II itself does).
#'
#' @examples
#' as_male <- example_asthma("male")
#' as_male$inputs
#' head(as_male$observed)
#' @export
example_asthma <- function(sex = c("male", "female"), population = 1000) {
  sex <- match.arg(sex)
  csv <- system.file("extdata", "example_asthma.csv", package = "DisModR")
  if (!nzchar(csv)) {
    here <- normalizePath(file.path(getwd(), "inst", "extdata",
                                    "example_asthma.csv"),
                          mustWork = FALSE)
    if (file.exists(here)) csv <- here
  }
  if (!nzchar(csv) || !file.exists(csv))
    stop("Could not locate example_asthma.csv -- is the package installed?",
         call. = FALSE)
  d <- utils::read.csv(csv, comment.char = "#", check.names = FALSE)
  d <- d[d$sex == sex, , drop = FALSE]
  ## close the open-ended top age band at 100 years.
  d$age_upper[d$age_upper >= 999] <- 100

  ## Convert per-1000 rates to per-person-year hazards. Treat the published
  ## "prevalence" as a proportion (per 1000) -> divide by 1000. Treat
  ## "remission" and "mortality" as rates per 1000 person-years -> divide
  ## by 1000.
  prev_obs <- d$prevalence_per1000 / 1000
  rem_obs  <- d$remission_per1000  / 1000
  mort_obs <- d$mortality_per1000  / 1000

  age <- d$age_lower

  inputs <- dismod_inputs(
    age   = age,
    i     = 0,                    # incidence is what we'll back-calculate
    r     = rem_obs,
    f     = 0,                    # case fatality also unknown a priori
    m_all = mort_obs + 0,         # observed mortality stands in for m_all
    p_init = prev_obs[1],         # the paper assumes prevalence at birth
                                  # is zero, but the "0-4" band already has
                                  # non-zero prevalence -- we plant it as
                                  # initial condition here for the forward
                                  # demonstration. The simplex solver does
                                  # not use this.
    population = population
  )

  observed <- data.frame(
    age_lower  = d$age_lower,
    age_upper  = d$age_upper,
    sex        = d$sex,
    prevalence = prev_obs,
    remission  = rem_obs,
    mortality  = mort_obs
  )

  list(inputs = inputs, observed = observed)
}


#' Teaching example: IHD-shaped age-specific hazards (synthetic)
#'
#' Returns a \code{\link{dismod_inputs}} object with age-specific hazards
#' qualitatively shaped like ischaemic heart disease -- zero in childhood,
#' rising sharply with age, near-zero remission, substantial excess
#' mortality. \strong{Synthetic; not a verbatim reproduction of any
#' published study.} Use \code{\link{example_asthma}} for a paper-faithful
#' validation case.
#'
#' @return A \code{dismod_inputs} object.
#' @export
example_ihd <- function() {
  csv <- system.file("extdata", "example_ihd.csv", package = "DisModR")
  if (csv == "") {
    here <- normalizePath(file.path(getwd(), "inst", "extdata",
                                    "example_ihd.csv"),
                          mustWork = FALSE)
    if (file.exists(here)) csv <- here
  }
  if (!nzchar(csv) || !file.exists(csv))
    stop("Could not locate example_ihd.csv.", call. = FALSE)
  d <- utils::read.csv(csv, check.names = FALSE)
  dismod_inputs(
    age   = d$age,
    i     = d$incidence,
    r     = d$remission,
    f     = d$excess_mortality,
    m     = d$background_mortality,
    p_init = 0,
    population = 1e5
  )
}
