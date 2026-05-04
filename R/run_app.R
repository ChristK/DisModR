## ---------------------------------------------------------------------------
## run_app.R
##
## Public launcher for the bundled Shiny app, which lives at
## inst/shiny/app.R inside the installed package.
## ---------------------------------------------------------------------------

#' Launch the DisModR Shiny graphical interface
#'
#' Opens a Shiny application that mimics the workflow of the original DisMod II
#' GUI: an editable spreadsheet of age-specific i, r, f and m, a dropdown to
#' choose forward solve or inverse solve, on-screen plots of all outputs, and
#' a CSV import/export. The app is fully self-contained and runs locally; no
#' server connection is required.
#'
#' @param ... Additional arguments passed to \code{\link[shiny]{runApp}},
#'   such as \code{launch.browser = TRUE} or \code{port = 4321}.
#' @return Called for its side effect.
#' @examples
#' \dontrun{ run_dismod_app() }
#' @export
run_dismod_app <- function(...) {
  for (pkg in c("shiny", "bslib", "DT", "plotly", "data.table")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop(sprintf("Package '%s' is required to run the GUI; ", pkg),
           "install it with install.packages('", pkg, "').", call. = FALSE)
  }
  app_dir <- system.file("shiny", package = "DisModR")
  if (!nzchar(app_dir)) {
    here <- normalizePath(file.path(getwd(), "inst", "shiny"),
                          mustWork = FALSE)
    if (dir.exists(here)) app_dir <- here
  }
  if (!nzchar(app_dir) || !dir.exists(app_dir))
    stop("Could not locate the Shiny app directory.", call. = FALSE)
  shiny::runApp(app_dir, ...)
}
