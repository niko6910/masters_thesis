# ============================================================
# Geometric mean-reversion model: reusable valuation functions
# Comparable to loechte_functions.R (arithmetic OU)
# ============================================================
# Under Q: Y = log(X), dY = kappa_hat*(theta_hat_star-Y)dt
#                         + sigma_hat*dW^Q.
# Ship valuation is NOT performed here: see geometric_ship_cn.R.

# ------------------------------------------------------------
# Match geometric stationary mean/variance of X to arithmetic OU
# ------------------------------------------------------------
match_geometric_parameters <- function(kappa, theta_star, sigma) {
  if (any(kappa <= 0) || any(theta_star <= 0) || any(sigma < 0)) {
    stop("Require kappa > 0, theta_star > 0 and sigma >= 0.")
  }
  sigma_hat <- sqrt(2 * kappa * log1p(sigma^2 / (2 * kappa * theta_star^2)))
  theta_hat_star <- log(theta_star) - sigma_hat^2 / (4 * kappa)
  list(kappa_hat = kappa, theta_hat_star = theta_hat_star, sigma_hat = sigma_hat)
}

# ------------------------------------------------------------
# A_func, discount_factor_func: same conventions as Løchte
# ------------------------------------------------------------
A_func <- function(tau, delta) {
  if (length(delta) != 1L || !is.finite(delta)) stop("delta must be finite.")
  if (abs(delta) < 1e-12) return(tau)
  -expm1(-tau * delta) / delta
}

discount_factor_func <- function(tau, delta) exp(-tau * delta)

# ------------------------------------------------------------
# E^Q_t[X(t+tau)] (daily USD); vectorized in X and tau
# ------------------------------------------------------------
expected_freight_g_func <- function(X, tau, model_par) {
  if (any(!is.finite(X)) || any(X <= 0) || any(tau < 0)) {
    stop("X must be positive and tau non-negative.")
  }
  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat
  decay <- exp(-kappa * tau)
  mean_y <- theta + (log(X) - theta) * decay
  var_y <- sigma^2 * (-expm1(-2 * kappa * tau)) / (2 * kappa)
  exp(mean_y + 0.5 * var_y)
}

# ------------------------------------------------------------
# V_g_flow_func: discounted EXPECTED freight flow (USD/day x years)
# Integration remains suitable for fair charter rates; ship values
# are calculated exclusively by the finite-difference ship solver.
# ------------------------------------------------------------
V_g_flow_func <- function(X, time, maturity, theta_hat_star,
                          kappa_hat, sigma_hat, r) {
  if (maturity < time || any(X <= 0) || any(!is.finite(X))) {
    stop("Invalid freight rate or contract dates.")
  }
  if (maturity == time) return(rep(0, length(X)))
  pars <- list(theta_hat_star = theta_hat_star,
               kappa_hat = kappa_hat, sigma_hat = sigma_hat)
  vapply(X, function(x) {
    stats::integrate(function(tau) {
      exp(-r * tau) * expected_freight_g_func(x, tau, pars)
    }, lower = 0, upper = maturity - time, rel.tol = 1e-9)$value
  }, numeric(1))
}

fair_tc_rate_g_func <- function(X, time, maturity, theta_hat_star,
                                kappa_hat, sigma_hat, r) {
  if (maturity <= time) stop("Maturity must be after valuation time.")
  V_g_flow_func(X, time, maturity, theta_hat_star,
                kappa_hat, sigma_hat, r) / A_func(maturity - time, r)
}

make_table_1_g <- function(model_par, table_input) {
  out <- matrix(NA_real_, length(model_par$kappa_hat),
                length(table_input$spot_rate_0),
                dimnames = list(model_par$kappa_hat, table_input$spot_rate_0))
  for (i in seq_along(model_par$kappa_hat)) {
    out[i, ] <- fair_tc_rate_g_func(
      X = table_input$spot_rate_0, time = table_input$time,
      maturity = table_input$maturity,
      theta_hat_star = model_par$theta_hat_star[i],
      kappa_hat = model_par$kappa_hat[i],
      sigma_hat = model_par$sigma_hat[i], r = model_par$r)
  }
  out
}

make_table_2_g <- function(model_par, table_input) {
  fair <- fair_tc_rate_g_func(
    X = table_input$spot_rate_0, time = table_input$time,
    maturity = table_input$maturity,
    theta_hat_star = model_par$theta_hat_star,
    kappa_hat = model_par$kappa_hat, sigma_hat = model_par$sigma_hat,
    r = model_par$r)
  rates <- table_input$previously_fixed_rate
  values <- 360 * outer(fair, rates, "-") *
    A_func(table_input$maturity - table_input$time, model_par$r) / 1e6
  colnames(values) <- as.character(rates)
  data.frame(spot_rate_0 = table_input$spot_rate_0,
             current_daily_tc_rate = fair, values, check.names = FALSE)
}
