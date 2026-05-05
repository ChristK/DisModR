## ---------------------------------------------------------------------------
## inst/shiny/app.R
##
## Self-contained Shiny app for the DisModR package. Re-creates the workflow
## of the original DisMod II GUI with three solve families:
##
##   * forward                       solve_dismod()
##   * inverse: bisection            solve_dismod_inverse() -- one unknown
##   * inverse: sequential simplex   solve_dismod_simplex() -- DisMod II default
##   * inverse: joint with smoothness  solve_dismod_joint()   -- 3*n_age params
##
## Built with base R + plotly's native R API (no ggplot2 / dplyr / tidyr) per
## project convention; data manipulation uses data.table where non-trivial.
## Launch with DisModR::run_dismod_app().
## ---------------------------------------------------------------------------

library(shiny)
library(bslib)
library(DT)
library(plotly)
library(data.table)
library(DisModR)

## ----- helpers --------------------------------------------------------------

default_inputs <- function() {
  inp <- DisModR::example_ihd()
  data.table(
    age                    = inp$age,
    incidence              = inp$i,
    remission              = inp$r,
    excess_mortality       = inp$f,
    background_mortality   = inp$m,
    observed_prevalence    = NA_real_,
    observed_disease_mort  = NA_real_
  )
}

solve_modes <- c(
  "Forward (i, r, f, m known)"                                     = "forward",
  "Inverse: bisection on incidence i (need observed prevalence)"   = "inv_i",
  "Inverse: bisection on remission r"                              = "inv_r",
  "Inverse: bisection on excess mortality f"                       = "inv_f",
  "Inverse: sequential simplex (recover i and f)"                  = "simplex",
  "Inverse: joint with smoothness (recover i and f)"               = "joint"
)

quantity_choices <- c(
  "Prevalence"                  = "prevalence",
  "Incidence hazard"            = "incidence_hazard",
  "Remission hazard"            = "remission_hazard",
  "Excess mortality"            = "excess_mortality",
  "Background mortality"        = "background_mortality",
  "All-cause mortality"         = "all_cause_mortality",
  "Relative risk of death"      = "rr_mortality",
  "Incident cases per interval" = "incident_cases",
  "Disease deaths per interval" = "deaths_excess",
  "Disease duration (years)"    = "duration_years"
)

smooth_methods <- c(
  "(none)"                            = "none",
  "Cubic smoothing spline"            = "spline",
  "Cubic spline interpolation"        = "cubic_spline",
  "Piecewise linear"                  = "linear",
  "Polynomial (order 3)"              = "polynomial",
  "Loess"                             = "loess",
  "Sigmoid (4-parameter logistic)"    = "sigmoid",
  "Exponential rise-to-asymptote"     = "exponential",
  "Moving average (DisMod II)"        = "moving_average",
  "Monotone (isotonic + spline)"      = "monotone"
)

## Per-column metadata used by the pre-smoothing UI and the
## smoothed_data() reactive. Links match the natural domain of each
## quantity: logit for prevalence (in [0,1]), log for hazards.
smoothable_cols <- c("incidence", "remission", "excess_mortality",
                     "background_mortality", "observed_prevalence",
                     "observed_disease_mort")

column_labels <- c(
  incidence              = "Incidence (i)",
  remission              = "Remission (r)",
  excess_mortality       = "Excess mortality (f)",
  background_mortality   = "Background mortality (m)",
  observed_prevalence    = "Observed prevalence",
  observed_disease_mort  = "Observed disease mortality"
)

column_links <- c(
  incidence              = "log",
  remission              = "log",
  excess_mortality       = "log",
  background_mortality   = "log",
  observed_prevalence    = "logit",
  observed_disease_mort  = "log"
)

## ----- UI -------------------------------------------------------------------

ui <- page_sidebar(
  title  = "DisModR -- DisMod II in R",
  theme  = bs_theme(version = 5, bootswatch = "flatly"),
  sidebar = sidebar(
    width = 380,
    h5("Solve mode"),
    selectInput("mode", NULL, choices = solve_modes, selected = "forward"),
    helpText("Forward uses the four hazard columns. Bisection inverse modes",
             " use 'observed_prevalence' and the other two hazard columns.",
             " Simplex / joint use 'observed_prevalence', 'remission', and",
             " 'observed_disease_mort' to recover incidence and excess",
             " mortality."),
    hr(),

    ## ---- input pre-smoothing (DisMod II "Adjust input") ----
    h5("Pre-smooth observed inputs"),
    helpText("Replicates DisMod II's 'Adjust input -> Smooth / Fit / Interpolate'",
             " stage. Choose a method per column; '(none)' leaves it",
             " untouched. Inspect the result on the 'Smoothing preview'",
             " tab before pressing Solve."),
    selectInput("smooth_incidence",            "Incidence (i)",
                choices = smooth_methods, selected = "none"),
    selectInput("smooth_remission",            "Remission (r)",
                choices = smooth_methods, selected = "none"),
    selectInput("smooth_excess_mortality",     "Excess mortality (f)",
                choices = smooth_methods, selected = "none"),
    selectInput("smooth_background_mortality", "Background mortality (m)",
                choices = smooth_methods, selected = "none"),
    selectInput("smooth_observed_prevalence",  "Observed prevalence",
                choices = smooth_methods, selected = "none"),
    selectInput("smooth_observed_disease_mort","Observed disease mortality",
                choices = smooth_methods, selected = "none"),
    hr(),

    ## ---- joint-solver smoothness ----
    conditionalPanel(
      condition = "input.mode == 'joint'",
      h5("Joint solver smoothness penalties"),
      sliderInput("lam_i", "lambda for incidence",  0, 50, 5,  step = 0.5),
      sliderInput("lam_r", "lambda for remission",  0, 50, 1,  step = 0.5),
      sliderInput("lam_f", "lambda for excess mort.", 0, 50, 5,  step = 0.5),
      selectInput("diff_order", "Difference order",
                  c("First (penalise slope)" = 1L,
                    "Second (penalise curvature)" = 2L),
                  selected = 2L),
      hr()
    ),

    ## ---- data IO ----
    h5("Data"),
    fileInput("upload", "Import CSV",
              accept = c(".csv", "text/csv")),
    downloadButton("download", "Export inputs (CSV)",
                   class = "btn-sm btn-outline-secondary"),
    actionButton("reset_data", "Reset to IHD example",
                 class = "btn-sm btn-outline-secondary"),
    actionButton("load_asthma", "Load asthma example (paper)",
                 class = "btn-sm btn-outline-secondary"),
    hr(),

    h5("Display"),
    selectInput("quantity", "Plot quantity",
                choices = quantity_choices, selected = "prevalence"),
    hr(),

    ## ---- time trends (dynamic mode, forward only) ----
    h5("Time trends (forward mode)"),
    helpText("Annual percentage change going forward in calendar time. ",
             "Negative -> rates were higher in the past. Any non-zero ",
             "value triggers the dynamic solver, which simulates each ",
             "age's cohort through its history of rates."),
    sliderInput("trend_i_pct", "Incidence (%/yr)",       -5, 5, 0, 0.1),
    sliderInput("trend_r_pct", "Remission (%/yr)",       -5, 5, 0, 0.1),
    sliderInput("trend_f_pct", "Excess mortality (%/yr)",-5, 5, 0, 0.1),
    sliderInput("trend_m_pct", "All-cause mortality (%/yr)", -5, 5, 0, 0.1),
    numericInput("ref_year", "Reference year",
                 value = 2025, min = 1900, max = 2100),
    hr(),

    h5("Uncertainty (forward mode)"),
    checkboxInput("uncert", "Run Monte-Carlo bands", FALSE),
    sliderInput("n_sims", "Replicates", 100, 5000, 500, 100),
    sliderInput("rel_se", "Relative SE on each rate (%)", 0, 50, 10, 1),

    actionButton("solve", "Solve", class = "btn-primary w-100 mt-2"),
    hr(),
    tags$small(
      "Reference: Barendregt JJ, van Oortmarssen GJ, Vos T, Murray CJL.",
      tags$em("A generic model for the assessment of disease epidemiology: ",
              "the computational basis of DisMod II."),
      "Population Health Metrics 2003;1(1):4."
    )
  ),
  navset_card_tab(
    nav_panel(
      "Inputs",
      h5("Edit the cells directly, then press Solve."),
      DTOutput("input_table")
    ),
    nav_panel(
      "Smoothing preview",
      h5("Raw inputs (red) versus smoothed inputs (blue)."),
      helpText("Pick a method for each column in the sidebar, then choose",
               " which column to inspect here. The smoothed values shown",
               " are exactly what the solver will see when you press",
               " Solve."),
      selectInput("preview_col", "Column",
                  choices = stats::setNames(names(column_labels),
                                            unname(column_labels)),
                  selected = "observed_prevalence"),
      plotlyOutput("plot_smooth_preview", height = "480px"),
      hr(),
      h6("Smoothed inputs table (NA = no smoothing requested or no data)"),
      DTOutput("smoothed_table")
    ),
    nav_panel(
      "Plot",
      plotlyOutput("plot_main", height = "520px"),
      hr(),
      verbatimTextOutput("summary_box")
    ),
    nav_panel(
      "Output table",
      DTOutput("output_table")
    ),
    nav_panel(
      "Notes",
      h5("Conventions"),
      p("All hazards are instantaneous rates per person-year. Age values ",
        "are the LEFT edge of each age interval."),
      p(strong("Forward mode"), "uses i, r, f, and the background mortality m ",
        "from the input table; output prevalence, mortality and counts are ",
        "computed from the closed-form solution."),
      p(strong("Bisection inverse"), "modes solve for one of i, r, or f at a ",
        "time so that the model-predicted prevalence matches the ",
        "observed_prevalence column. The other two hazards must be supplied."),
      p(strong("Sequential simplex"), "is the original DisMod II default. It ",
        "fits incidence and case fatality jointly at each age group ",
        "(downhill simplex / Nelder-Mead) so the model output matches the ",
        "observed prevalence, remission and disease-specific mortality. ",
        "Treats each age group independently."),
      p(strong("Joint with smoothness"), "fits the same three rates across ",
        "all age groups simultaneously (3 * n_age parameters), with ",
        "second-difference smoothness penalties on each log-rate ",
        "trajectory. Higher lambda = smoother. Recommended for noisy ",
        "inputs where you want a smooth output even at the cost of ",
        "some fit accuracy."),
      p(strong("Pre-smoothing"), " lets you pick one of nine smoothers ",
        "independently per input column (incidence, remission, excess ",
        "mortality, background mortality, observed prevalence, observed ",
        "disease mortality) before the solver runs. Replicates DisMod ",
        "II's 'Adjust input' tab. Default is no smoothing for any ",
        "column. Use the 'Smoothing preview' tab to inspect the raw vs ",
        "smoothed curves before pressing Solve; the smoothed values are ",
        "what the solver sees in every mode (forward, bisection, ",
        "simplex, joint)."),
      p(strong("Time trends"), " (forward mode only). Annual percentage ",
        "change in each rate going forward in calendar time. A trend of ",
        "-2%/yr means the rate has been declining 2% per year, so 30 ",
        "years ago it was about 1.83x the current value. Any non-zero ",
        "slider triggers solve_dismod_dynamic(), which simulates each ",
        "age's cohort through their lived history of rates rather than ",
        "treating the cross-section as a single steady-state cohort. ",
        "Replicates DisMod II's dynamic mode (paper p. 5, dismod2_notes.doc).")
    )
  )
)

## ----- server ---------------------------------------------------------------

server <- function(input, output, session) {

  data_rv <- reactiveVal(default_inputs())
  fit_rv  <- reactiveVal(NULL)
  unc_rv  <- reactiveVal(NULL)

  ## --- per-column smoothing ------------------------------------------------
  ## Reactive: which method is selected for each smoothable column.
  smooth_methods_chosen <- reactive({
    list(
      incidence              = input$smooth_incidence,
      remission              = input$smooth_remission,
      excess_mortality       = input$smooth_excess_mortality,
      background_mortality   = input$smooth_background_mortality,
      observed_prevalence    = input$smooth_observed_prevalence,
      observed_disease_mort  = input$smooth_observed_disease_mort
    )
  })

  ## Reactive: smoothed copy of data_rv(). Columns whose method is
  ## "(none)" or which have <3 non-NA points are passed through
  ## untouched. Smoothing failures are reported once per column and
  ## the raw column is preserved.
  smoothed_data <- reactive({
    d <- copy(data_rv())
    meths <- smooth_methods_chosen()
    age <- d$age
    for (col in smoothable_cols) {
      m <- meths[[col]]
      if (is.null(m) || identical(m, "none")) next
      yvec <- d[[col]]
      if (sum(!is.na(yvec)) < 3L) next
      sm <- tryCatch(
        DisModR::dismod_smooth(age, yvec, method = m,
                               link = column_links[[col]]),
        error = function(e) {
          showNotification(
            sprintf("Smoothing '%s' for %s failed: %s",
                    m, column_labels[[col]], conditionMessage(e)),
            type = "warning", duration = 6)
          NULL
        })
      if (!is.null(sm)) {
        ## set() avoids a full copy and keeps the column numeric.
        set(d, j = col, value = as.numeric(sm$fitted))
      }
    }
    d
  })

  ## --- table editing -------------------------------------------------------
  output$input_table <- renderDT({
    datatable(as.data.frame(data_rv()), editable = TRUE, rownames = FALSE,
              options = list(pageLength = 25, dom = "tip"))
  })
  observeEvent(input$input_table_cell_edit, {
    info <- input$input_table_cell_edit
    d <- copy(data_rv())
    set(d, i = as.integer(info$row), j = as.integer(info$col + 1L),
        value = as.numeric(info$value))
    data_rv(d)
  })

  observeEvent(input$reset_data,  { data_rv(default_inputs()) })

  observeEvent(input$load_asthma, {
    a <- DisModR::example_asthma("male")
    d <- data.table(
      age                   = a$inputs$age,
      incidence             = NA_real_,
      remission             = a$observed$remission,
      excess_mortality      = NA_real_,
      background_mortality  = a$observed$mortality,
      observed_prevalence   = a$observed$prevalence,
      observed_disease_mort = a$observed$mortality
    )
    data_rv(d)
  })

  observeEvent(input$upload, {
    req(input$upload)
    new <- tryCatch(fread(input$upload$datapath),
                    error = function(e) NULL)
    needed <- c("age", "incidence", "remission", "excess_mortality",
                "background_mortality")
    if (is.null(new) || !all(needed %in% names(new))) {
      showNotification(
        paste("CSV must contain columns:", paste(needed, collapse = ", ")),
        type = "error", duration = 8)
      return()
    }
    if (!"observed_prevalence"   %in% names(new))
      new[, observed_prevalence   := NA_real_]
    if (!"observed_disease_mort" %in% names(new))
      new[, observed_disease_mort := NA_real_]
    data_rv(new[, c(needed, "observed_prevalence",
                    "observed_disease_mort"), with = FALSE])
  })

  output$download <- downloadHandler(
    filename = function() paste0("dismod_inputs_",
                                 format(Sys.Date(), "%Y%m%d"), ".csv"),
    content  = function(file) fwrite(data_rv(), file)
  )

  ## --- helper: build the observed list for simplex / joint -----------------
  build_observed <- function(d) {
    obs <- list()
    if (any(!is.na(d$observed_prevalence)))
      obs$prevalence <- d$observed_prevalence
    if (any(!is.na(d$remission)))
      obs$r <- d$remission
    if (any(!is.na(d$observed_disease_mort)))
      obs$disease_mortality <- d$observed_disease_mort
    obs
  }

  ## --- solve ---------------------------------------------------------------
  observeEvent(input$solve, {
    ## Use the smoothed copy of the inputs across every solve mode so
    ## the user-visible smoothing on the preview tab is exactly what
    ## the solver sees.
    d <- smoothed_data()

    ## Build trend list from sliders (dynamic mode if any non-zero).
    pct_to_mult <- function(p) 1 + p / 100
    trend_list <- list(
      i = pct_to_mult(input$trend_i_pct),
      r = pct_to_mult(input$trend_r_pct),
      f = pct_to_mult(input$trend_f_pct),
      m_all = pct_to_mult(input$trend_m_pct)
    )
    use_dynamic <- any(c(input$trend_i_pct, input$trend_r_pct,
                         input$trend_f_pct, input$trend_m_pct) != 0)

    fit <- tryCatch({
      switch(input$mode,
        forward = {
          inp <- DisModR::dismod_inputs(
            age = d$age, i = d$incidence, r = d$remission,
            f = d$excess_mortality, m = d$background_mortality)
          if (use_dynamic) {
            DisModR::solve_dismod_dynamic(
              inp, trend = trend_list,
              reference_year = input$ref_year)
          } else {
            DisModR::solve_dismod(inp)
          }
        },
        inv_i = DisModR::solve_dismod_inverse(
          age = d$age, prevalence = d$observed_prevalence,
          r = d$remission, f = d$excess_mortality,
          m = d$background_mortality),
        inv_r = DisModR::solve_dismod_inverse(
          age = d$age, prevalence = d$observed_prevalence,
          i = d$incidence, f = d$excess_mortality,
          m = d$background_mortality),
        inv_f = DisModR::solve_dismod_inverse(
          age = d$age, prevalence = d$observed_prevalence,
          i = d$incidence, r = d$remission,
          m = d$background_mortality),
        simplex = DisModR::solve_dismod_simplex(
          age = d$age, observed = build_observed(d),
          smooth = NULL),
        joint = DisModR::solve_dismod_joint(
          age = d$age, observed = build_observed(d),
          smoothness = list(i = input$lam_i,
                            r = input$lam_r,
                            f = input$lam_f),
          diff_order = as.integer(input$diff_order),
          warm_start = TRUE)
      )
    }, error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 8)
      NULL
    })
    req(fit)
    fit_rv(fit)

    ## --- uncertainty (forward only) ---
    if (input$mode == "forward" && isTRUE(input$uncert)) {
      withProgress(message = "Running Monte-Carlo simulation",
                   value = 0.1, {
        rel <- input$rel_se / 100
        inp <- fit$inputs
        se_list <- list(
          i = inp$i * rel, r = inp$r * rel,
          f = inp$f * rel, m = inp$m * rel
        )
        unc <- DisModR::dismod_uncertainty(
          inputs = inp, se = se_list,
          n_sims = input$n_sims, seed = 1L)
        unc_rv(unc)
      })
    } else unc_rv(NULL)
  }, ignoreInit = TRUE)

  ## --- smoothing preview ---------------------------------------------------
  output$plot_smooth_preview <- renderPlotly({
    col <- input$preview_col
    req(col)
    d  <- data_rv()
    ds <- smoothed_data()
    raw <- d[[col]]
    sm  <- ds[[col]]
    age <- d$age
    label <- column_labels[[col]]
    method <- smooth_methods_chosen()[[col]] %||% "none"

    p <- plot_ly() |>
      add_trace(x = age, y = raw,
                type = "scatter", mode = "markers",
                marker = list(color = "#e74c3c", size = 8),
                name = "raw",
                hovertemplate = "age %{x}<br>raw: %{y:.5f}<extra></extra>")

    if (!identical(method, "none") && any(!is.na(sm))) {
      p <- p |>
        add_trace(x = age, y = sm,
                  type = "scatter", mode = "lines+markers",
                  line   = list(color = "#2c3e50", width = 2),
                  marker = list(color = "#2c3e50", size = 6),
                  name   = paste0("smoothed (", method, ")"),
                  hovertemplate = paste0("age %{x}<br>smoothed: ",
                                         "%{y:.5f}<extra></extra>"))
    }
    p |> layout(
      title = list(text = paste("Smoothing preview:", label), x = 0.05),
      xaxis = list(title = "Age (years)"),
      yaxis = list(title = label),
      hovermode = "x unified",
      legend = list(orientation = "h", x = 0, y = 1.08)
    )
  })

  output$smoothed_table <- renderDT({
    d  <- data_rv()
    ds <- smoothed_data()
    meths <- smooth_methods_chosen()
    out <- data.table(age = d$age)
    for (col in smoothable_cols) {
      m <- meths[[col]]
      if (is.null(m) || identical(m, "none")) {
        out[, (col) := NA_real_]
      } else {
        out[, (col) := ds[[col]]]
      }
    }
    datatable(round_df(as.data.frame(out), 6), rownames = FALSE,
              options = list(pageLength = 25, dom = "tip"))
  })

  ## --- plot ----------------------------------------------------------------
  output$plot_main <- renderPlotly({
    fit <- fit_rv(); req(fit)
    qty <- input$quantity
    qty_label <- names(quantity_choices)[quantity_choices == qty]
    tab <- as.data.table(fit$age_table)

    p <- plot_ly() |>
      add_trace(x = tab$age, y = tab[[qty]],
                type = "scatter", mode = "lines+markers",
                line   = list(color = "#2c3e50", width = 2),
                marker = list(color = "#2c3e50", size = 6),
                name   = qty_label,
                hovertemplate = paste0("age %{x}<br>", qty_label,
                                       ": %{y:.5f}<extra></extra>"))

    if (!is.null(unc_rv())) {
      summ <- as.data.table(unc_rv()$summary)
      band <- summ[quantity == qty, .(age, p2.5, p97.5)]
      if (nrow(band) > 0) {
        p <- p |>
          add_ribbons(x = band$age, ymin = band$p2.5, ymax = band$p97.5,
                      line  = list(width = 0),
                      fillcolor = "rgba(52, 152, 219, 0.20)",
                      name = "95% UI",
                      hoverinfo = "skip")
      }
    }

    ## Overlay observed values where they are present, for inverse modes.
    if (input$mode != "forward") {
      d <- data_rv()
      if (qty == "prevalence" && any(!is.na(d$observed_prevalence))) {
        p <- p |>
          add_trace(x = d$age, y = d$observed_prevalence,
                    type = "scatter", mode = "markers",
                    marker = list(color = "#e74c3c", size = 8),
                    name   = "observed",
                    hovertemplate = "age %{x}<br>observed: %{y:.5f}<extra></extra>")
      }
      if (qty == "remission_hazard" && any(!is.na(d$remission))) {
        p <- p |>
          add_trace(x = d$age, y = d$remission,
                    type = "scatter", mode = "markers",
                    marker = list(color = "#e74c3c", size = 8),
                    name = "observed")
      }
    }
    p |> layout(
      title = list(text = paste("DisMod II:", qty_label), x = 0.05),
      xaxis = list(title = "Age (years)"),
      yaxis = list(title = qty_label),
      hovermode = "x unified",
      legend = list(orientation = "h", x = 0, y = 1.08)
    )
  })

  output$summary_box <- renderPrint({
    fit <- fit_rv(); req(fit)
    cat("Method: ", fit$method %||% "barendregt_2003_two_step", "\n")
    if (!is.null(fit$reference_year))
      cat("Reference year:", fit$reference_year, "\n")
    if (!is.null(fit$trend) && length(fit$trend) > 0L) {
      cat("Trend multipliers (annual fwd):\n")
      for (nm in names(fit$trend)) {
        v <- fit$trend[[nm]]
        if (is.numeric(v) && length(v) == 1L)
          cat(sprintf("  %-5s %.4f  (%.2f%% per year)\n",
                      nm, v, (v - 1) * 100))
      }
    }
    if (!is.null(fit$smoothness))
      cat("Smoothness penalties:",
          paste(names(fit$smoothness), unlist(fit$smoothness),
                sep = "=", collapse = ", "),
          "\n")
    if (!is.null(fit$loss))
      cat("Total loss at optimum:", signif(fit$loss, 4), "\n")
    print(summary(fit))
  })

  output$output_table <- renderDT({
    fit <- fit_rv(); req(fit)
    datatable(round_df(as.data.frame(fit$age_table), 6), rownames = FALSE,
              options = list(pageLength = 25, dom = "tip"))
  })
}

round_df <- function(df, digits) {
  num <- vapply(df, is.numeric, logical(1L))
  df[num] <- lapply(df[num], round, digits = digits)
  df
}

`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
