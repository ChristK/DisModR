## ---------------------------------------------------------------------------
## plot_methods.R
##
## A simple base-graphics S3 plot method for dismod_fit. Shiny app uses
## ggplot2/plotly directly; this is for command-line / vignette use.
## ---------------------------------------------------------------------------

#' Plot a DisMod fit
#'
#' Default base-R plot method. Draws a 2 x 3 panel: prevalence, incidence,
#' remission, excess mortality, all-cause mortality, and incident cases per
#' age interval.
#'
#' @param x A \code{dismod_fit} object.
#' @param which Optional integer vector selecting panels (1--6). Defaults
#'   to all six.
#' @param mfrow Optional layout override; defaults to \code{c(2, 3)} or a
#'   suitable layout for the chosen \code{which}.
#' @param ... Passed to underlying \code{plot()} calls.
#' @return Invisibly returns \code{x}.
#' @importFrom graphics par grid
#' @export
plot.dismod_fit <- function(x, which = 1:6, mfrow = NULL, ...) {

  tab <- x$age_table
  panels <- list(
    list(y = tab$prevalence,           ylab = "Prevalence",
         main = "Prevalence", log = ""),
    list(y = tab$incidence_hazard,     ylab = "i (per p-y)",
         main = "Incidence hazard", log = ""),
    list(y = tab$remission_hazard,     ylab = "r (per p-y)",
         main = "Remission hazard", log = ""),
    list(y = tab$excess_mortality,     ylab = "f (per p-y)",
         main = "Excess mortality", log = ""),
    list(y = tab$all_cause_mortality,  ylab = "m_all (per p-y)",
         main = "All-cause mortality", log = "y"),
    list(y = tab$incident_cases,       ylab = "incident cases",
         main = "Incident cases per interval", log = "")
  )
  panels <- panels[which]

  op <- par(no.readonly = TRUE); on.exit(par(op))
  if (is.null(mfrow)) {
    nP  <- length(panels)
    nc  <- ceiling(sqrt(nP)); nr <- ceiling(nP / nc)
    par(mfrow = c(nr, nc), mar = c(4, 4, 2, 1))
  } else par(mfrow = mfrow, mar = c(4, 4, 2, 1))

  for (p in panels) {
    ylim <- if (p$log == "y") {
      yy <- p$y[is.finite(p$y) & p$y > 0]
      if (length(yy)) range(yy) else c(1e-5, 1)
    } else range(c(0, p$y), na.rm = TRUE)
    plot(tab$age, p$y, type = "o", pch = 19, cex = 0.6,
         xlab = "Age (years)", ylab = p$ylab, main = p$main,
         ylim = ylim, log = p$log, ...)
    grid(col = "grey85", lty = 1)
  }
  invisible(x)
}
