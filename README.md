# DisModR

<!-- badges: start -->
[![R-CMD-check](https://github.com/ChristK/DisModR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ChristK/DisModR/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/ChristK/DisModR/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/ChristK/DisModR/actions/workflows/test-coverage.yaml)
[![Codecov test coverage](https://codecov.io/gh/ChristK/DisModR/branch/main/graph/badge.svg)](https://app.codecov.io/gh/ChristK/DisModR)
<!-- badges: end -->

A modern R re-implementation of the **DisMod II** generic disease model.

DisMod II was a Microsoft Windows tool distributed by the World Health
Organization for the Global Burden of Disease 2000 study. It is now
abandonware (Windows-only, last updated 2008) and increasingly painful to
run on modern systems. `DisModR` ports its mathematical core into a
clean, scriptable R package and ships a Shiny graphical interface that
recreates the original workflow.

The model and equations follow:

> Barendregt JJ, van Oortmarssen GJ, Vos T, Murray CJL. **A generic model for
> the assessment of disease epidemiology: the computational basis of
> DisMod II.** *Population Health Metrics* 2003;1(1):4.
> <https://doi.org/10.1186/1478-7954-1-4>

## What it does

Given any three age-specific quantities from the set

* incidence rate `i`
* remission rate `r`
* excess (disease-attributable) mortality rate `f`
* prevalence `p`
* background or all-cause mortality `m` / `m_all`

`DisModR` recovers the others by solving the three-compartment system

```
dS/da = -(i + m) S + r C        (healthy)
dC/da =  i S - (r + f + m) C    (cases)
```

across each age interval analytically (closed-form 2x2 matrix exponential —
no numerical ODE integration required) and producing internally consistent
age-specific outputs across the life course.

## Install

```r
# from a local clone
install.packages("remotes")
remotes::install_local("path/to/DisModR")

# or from GitHub once published
# remotes::install_github("ChristK/DisModR")
```

## Quick start

```r
library(DisModR)

# The shipped example is a teaching dataset shaped like IHD, NOT a
# verbatim copy of any published worked example.
inp <- example_ihd()
fit <- solve_dismod(inp)

plot(fit)               # six-panel base graphics
summary(fit)

# Inverse: solve for incidence given prevalence + r, f, m
rec <- solve_dismod_inverse(
  age        = fit$age_table$age,
  prevalence = fit$age_table$prevalence,
  r = inp$r, f = inp$f, m = inp$m
)

# Monte-Carlo uncertainty
unc <- dismod_uncertainty(
  inputs = inp,
  se     = list(i = inp$i * 0.10, f = inp$f * 0.20),
  n_sims = 1000, seed = 1
)

# Shiny GUI
run_dismod_app()
```

## Structure

```
DisModR/
  R/
    00-package.R         package documentation
    equilibrium.R        eigenvalues + propagate_interval()
    solve_dismod.R       forward solver
    inverse.R            bisection inverse solver
    uncertainty.R        Monte-Carlo wrapper
    plot_methods.R       base-graphics S3 plot
    data.R               example_ihd loader
    utils.R              dismod_inputs() validator
    run_app.R            launches the Shiny GUI
  inst/
    extdata/example_ihd.csv
    shiny/app.R
    tinytest/                       unit tests (tinytest); installed with the package
      test_equilibrium.R            analytical propagator vs RK4 / hand algebra
      test_solve.R                  forward + inverse solvers on the IHD example
      test_dynamic.R                dynamic-mode solver (time trends)
      test_joint.R                  joint cross-age inverse solver
      test_smooth.R                 input smoothing / interpolation / curve fits
      test_paper_fidelity.R         fidelity to Barendregt et al. (2003)
      test_synthetic_validation.R   round-trip recovery of known hazards
  tests/
    tinytest.R           runner for R CMD check
  vignettes/
    DisModR-introduction.Rmd
```

## Status

Version 0.1.0. Core equilibrium engine, age-interval integration, inverse
solver and Monte-Carlo uncertainty are implemented and tested. The Shiny
app launches via `run_dismod_app()`. To reproduce the worked example from
Barendregt et al. (2003) verbatim, transcribe the published age-specific
input table into `inst/extdata/example_ihd.csv` and re-run the test suite.

## License

GPL-3 (GNU General Public License version 3). See <https://www.gnu.org/licenses/gpl-3.0.html>.
