## Tests for the analytical age-interval propagator and the algebra it relies
## on. Synthetic inputs where outputs can be verified against an RK4
## reference or by hand.

## --- eigenvalues match trace / det formulas ---------------------------------
i <- 0.05; r <- 0.02; f <- 0.10; m <- 0.01
lam <- DisModR:::.dismod_eigen(i, r, f, m)
expect_equal(length(lam), 2L,
             info = "two eigenvalues returned")
trace_A <- -(i + r + f + 2 * m)
det_A   <- m^2 + m * (i + r + f) + i * f
expect_equal(sum(lam),  trace_A, tolerance = 1e-10,
             info = "eigenvalues sum to trace")
expect_equal(prod(lam), det_A,   tolerance = 1e-10,
             info = "eigenvalues multiply to det")
expect_true(all(lam < 0),
            info = "both eigenvalues strictly negative when m > 0")


## --- propagate_interval conserves cohort when f = 0, m = 0 ------------------
out <- propagate_interval(state = c(0.7, 0.3),
                          i = 0.05, r = 0.02, f = 0, m = 0,
                          h = 5)
expect_equal(sum(out$state_end), 1.0, tolerance = 1e-10,
             info = "no deaths -> S + C conserved")
expect_equal(out$deaths_total, 0, tolerance = 1e-12,
             info = "no deaths counted")


## --- propagate_interval matches a fine-step RK4 reference -------------------
i <- 0.04; r <- 0.01; f <- 0.06; m <- 0.012
state <- c(0.95, 0.05); h <- 5
rk4_step <- function(y0, dt, n_steps) {
  rhs <- function(y) c(-(i + m) * y[1] + r * y[2],
                        i * y[1] - (r + f + m) * y[2])
  y <- y0
  for (s in seq_len(n_steps)) {
    k1 <- rhs(y); k2 <- rhs(y + dt / 2 * k1)
    k3 <- rhs(y + dt / 2 * k2); k4 <- rhs(y + dt * k3)
    y <- y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  y
}
rk4 <- rk4_step(state, dt = 0.001, n_steps = h / 0.001)
ana <- propagate_interval(state, i, r, f, m, h)$state_end
expect_equal(as.numeric(ana), rk4, tolerance = 1e-6,
             info = "matrix exp matches RK4 to 1e-6")


## --- Riccati prevalence ODE consistent with propagator ----------------------
p0 <- 0.05; i <- 0.03; r <- 0.005; f <- 0.05
dp_riccati <- prevalence_riccati(p0, i, r, f)
m  <- 0.01; h <- 0.01
S0 <- 1 - p0; C0 <- p0
out <- propagate_interval(c(S0, C0), i, r, f, m, h)
N1  <- sum(out$state_end); p1 <- out$state_end[2] / N1
dp_numeric <- (p1 - p0) / h
expect_equal(unname(dp_numeric), dp_riccati, tolerance = 1e-3,
             info = "Riccati formula matches numeric dp/da")


## --- propagate_interval rejects negative inputs -----------------------------
expect_error(propagate_interval(c(1, 0), -0.1, 0, 0, 0.01, 5),
             info = "negative incidence rejected")
expect_error(propagate_interval(c(-1, 0), 0.1, 0, 0, 0.01, 5),
             info = "negative state rejected")
