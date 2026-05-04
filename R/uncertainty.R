## ---------------------------------------------------------------------------
## uncertainty.R
##
## Monte-Carlo uncertainty propagation. Wraps solve_dismod() in N stochastic
## replicates drawn from user-supplied input distributions and summarises
## each output column as a median + percentile band.
## ---------------------------------------------------------------------------

#' Monte-Carlo uncertainty propagation for a DisMod fit
#'
#' Repeats a forward solve \code{n_sims} times, perturbing the input
#' rates according to user-supplied per-age standard errors (or an
#' arbitrary sampling function), and returns posterior-style summaries
#' on every output column.
#'
#' @param inputs A \code{\link{dismod_inputs}} object that defines the
#'   central estimates of the input rates.
#' @param se A named list of numeric vectors giving the per-age standard
#'   error for each rate to be perturbed. Names should be a subset of
#'   \code{c("i", "r", "f", "m", "m_all")}. Each vector must match the
#'   length of the age grid; scalars are recycled. Rates not named here
#'   are held at their central value.
#' @param distribution Either a single string in \code{"lognormal"} or
#'   \code{"normal"} applied to all perturbed rates, or a named list with
#'   one entry per perturbed rate. Lognormal is recommended for hazards
#'   because it guarantees non-negativity and is closed under
#'   multiplicative noise. With \code{"normal"} we truncate at zero.
#' @param sample_fun Optional. A function with signature
#'   \code{function(name, central, se, n_sims)} returning an
#'   \code{n_sims x length(central)} numeric matrix of draws. If supplied
#'   it overrides \code{distribution}.
#' @param n_sims Number of Monte-Carlo replicates. 1000 is plenty for
#'   95\% intervals; raise to 5000+ for tail estimates.
#' @param probs Numeric vector of summary quantiles to report. Defaults
#'   to \code{c(0.025, 0.5, 0.975)}.
#' @param parallel Logical. If \code{TRUE} and the \pkg{future.apply}
#'   package is installed, the Monte-Carlo loop runs in parallel via
#'   \code{future.apply::future_lapply()} respecting the user's existing
#'   future plan.
#' @param seed Optional integer seed for reproducibility (passed via
#'   \code{set.seed} in the serial case and via the L'Ecuyer streams in
#'   the parallel case).
#'
#' @return A list with elements
#'   \describe{
#'     \item{\code{summary}}{A data frame with columns \code{age},
#'           \code{quantity}, and one column per element of \code{probs}
#'           containing the requested quantiles.}
#'     \item{\code{draws}}{A 3-D array (\code{n_sims} x \code{n_age} x
#'           \code{n_quantities}) of raw simulation output.}
#'     \item{\code{central}}{The central (no-noise) \code{dismod_fit}.}
#'   }
#'
#' @examples
#' \dontrun{
#' inp <- example_ihd()
#' unc <- dismod_uncertainty(
#'   inputs = inp,
#'   se     = list(i = inp$i * 0.1, f = inp$f * 0.2),
#'   n_sims = 500,
#'   seed   = 1)
#' subset(unc$summary, quantity == "prevalence")
#' }
#' @importFrom stats rlnorm rnorm quantile setNames
#' @importFrom data.table data.table CJ :=
#' @export
dismod_uncertainty <- function(inputs,
                               se,
                               distribution = "lognormal",
                               sample_fun = NULL,
                               n_sims = 1000L,
                               probs = c(0.025, 0.5, 0.975),
                               parallel = FALSE,
                               seed = NULL) {

  if (!inherits(inputs, "dismod_inputs"))
    stop("`inputs` must be a `dismod_inputs` object.", call. = FALSE)
  if (!is.list(se) || is.null(names(se)))
    stop("`se` must be a named list of per-age standard errors.",
         call. = FALSE)
  bad <- setdiff(names(se), c("i", "r", "f", "m", "m_all"))
  if (length(bad))
    stop("Unknown rate name(s) in `se`: ", paste(bad, collapse = ", "),
         call. = FALSE)
  if (n_sims < 2) stop("`n_sims` must be at least 2.", call. = FALSE)

  n_age <- length(inputs$age)

  ## Standardise distribution into a named list. We accept either a single
  ## scalar string ("lognormal" / "normal") to be applied to every perturbed
  ## rate, or a named list with one entry per perturbed rate.
  if (is.character(distribution) && length(distribution) == 1L) {
    distribution <- setNames(as.list(rep(distribution, length(se))),
                             names(se))
  }
  if (!is.list(distribution) || !all(names(se) %in% names(distribution)))
    stop("`distribution` must be a single string or a named list ",
         "with one entry per perturbed rate.", call. = FALSE)

  if (!is.null(seed)) set.seed(seed)

  default_sampler <- function(name, central, sd, n) {
    sd <- if (length(sd) == 1L) rep(sd, length(central)) else sd
    if (length(sd) != length(central))
      stop(sprintf("se$%s length does not match age grid.", name),
           call. = FALSE)
    dist <- distribution[[name]]
    if (dist == "lognormal") {
      ## Match mean and SD of the log-normal to (central, sd) using
      ## standard moment-matching: if X ~ LN(mu, sigma2), E[X] = exp(mu +
      ## sigma2/2), Var[X] = (exp(sigma2)-1) exp(2 mu + sigma2).
      ## We solve for mu, sigma2 given mean and sd; if central == 0 we
      ## degenerate to a point mass at zero.
      out <- matrix(0, n, length(central))
      for (j in seq_along(central)) {
        mu_x <- central[j]
        sd_x <- sd[j]
        if (mu_x <= 0 || sd_x <= 0) {
          out[, j] <- mu_x
        } else {
          var_x  <- sd_x^2
          sigma2 <- log(1 + var_x / mu_x^2)
          mu     <- log(mu_x) - sigma2 / 2
          out[, j] <- rlnorm(n, meanlog = mu, sdlog = sqrt(sigma2))
        }
      }
      out
    } else if (dist == "normal") {
      out <- matrix(rnorm(n * length(central),
                          mean = rep(central, each = n),
                          sd   = rep(sd,      each = n)),
                    nrow = n)
      pmax(out, 0)            # truncate negatives
    } else {
      stop("Unknown distribution: ", dist, call. = FALSE)
    }
  }

  sampler <- if (is.null(sample_fun)) default_sampler else sample_fun

  ## Pre-draw all matrices so the simulation loop is cheap and reproducible.
  draws <- list()
  for (nm in names(se)) {
    central <- switch(nm,
                      i = inputs$i, r = inputs$r, f = inputs$f,
                      m = inputs$m %||% inputs$m_all,
                      m_all = inputs$m_all %||% inputs$m)
    if (is.null(central))
      stop(sprintf("Cannot perturb '%s': inputs has neither m nor m_all set.",
                   nm), call. = FALSE)
    draws[[nm]] <- sampler(nm, central, se[[nm]], n_sims)
  }

  ## One simulation: draw set of rates -> solve forward -> return age_table.
  one_sim <- function(s) {
    new_inp <- inputs
    for (nm in names(draws)) new_inp[[nm]] <- as.numeric(draws[[nm]][s, ])
    ## reapply class because list element assignment strips it.
    class(new_inp) <- "dismod_inputs"
    fit <- tryCatch(solve_dismod(new_inp),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    fit$age_table
  }

  if (isTRUE(parallel) && requireNamespace("future.apply",
                                           quietly = TRUE)) {
    sims <- future.apply::future_lapply(seq_len(n_sims), one_sim,
                                        future.seed = TRUE)
  } else {
    sims <- lapply(seq_len(n_sims), one_sim)
  }

  ok <- !vapply(sims, is.null, logical(1L))
  if (!any(ok)) stop("All Monte-Carlo replicates failed; check inputs.",
                     call. = FALSE)
  sims <- sims[ok]

  ## Stack into a 3-D array: n_sims x n_age x n_quantities.
  numeric_cols <- setdiff(names(sims[[1]]),
                          c("age"))
  numeric_cols <- numeric_cols[vapply(numeric_cols, function(cn)
                                      is.numeric(sims[[1]][[cn]]),
                                      logical(1L))]

  arr <- array(NA_real_,
               dim = c(length(sims), n_age, length(numeric_cols)),
               dimnames = list(sim = NULL, age = inputs$age,
                               quantity = numeric_cols))
  for (s in seq_along(sims)) {
    for (q in numeric_cols) arr[s, , q] <- sims[[s]][[q]]
  }

  ## Collapse to a long summary table -- one row per (age, quantity) with
  ## one column per quantile. data.table::CJ() does the cross-join.
  q_names <- paste0("p", sprintf("%g", probs * 100))
  summ <- data.table::CJ(age = inputs$age, quantity = numeric_cols,
                         sorted = FALSE)
  for (qn in q_names) summ[, (qn) := NA_real_]
  for (q in numeric_cols) {
    qmat <- arr[, , q, drop = TRUE]
    qq <- apply(qmat, 2, quantile, probs = probs, na.rm = TRUE,
                names = FALSE)
    rows <- summ$quantity == q
    for (j in seq_along(probs)) summ[rows, (q_names[j]) := qq[j, ]]
  }

  central_fit <- solve_dismod(inputs)
  list(summary = summ, draws = arr, central = central_fit)
}
