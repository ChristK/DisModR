## Smoke-test: ensure the Shiny app file parses + sources cleanly with the
## package loaded via devtools.
options(crayon.enabled = FALSE)
devtools::load_all("DisModR", quiet = TRUE)

## Parse the file (catches syntax errors).
parsed <- parse(file = "DisModR/inst/shiny/app.R")
cat("Parsed", length(parsed), "top-level expressions\n")

## Source the UI/server definitions in a child env (uses DisModR already
## attached via load_all). Stop just before shinyApp() to avoid launching.
e <- new.env(parent = globalenv())
for (i in seq_along(parsed)) {
  expr <- parsed[[i]]
  if (is.call(expr) && identical(expr[[1]], as.name("shinyApp"))) {
    cat("Reached shinyApp() call at expression", i, "- not invoking\n")
    break
  }
  eval(expr, envir = e)
}
cat("UI exists:", exists("ui", envir = e), "\n")
cat("Server exists:", exists("server", envir = e), "\n")
cat("solve_modes has", length(e$solve_modes), "modes:\n")
print(names(e$solve_modes))
