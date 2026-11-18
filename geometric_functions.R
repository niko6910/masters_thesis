# ============================================================
# Geometric mean-reversion model functions
# Reusable functions for valuation under geometric mean reversion
# ============================================================


# ------------------------------------------------------------
# match_geometric_parameters
# ------------------------------------------------------------

match_geometric_parameters <- function(kappa,
                                       theta_star,
                                       sigma) {

  if (any(kappa <= 0) || any(theta_star <= 0) || any(sigma < 0)) {
    stop("Require kappa > 0, theta_star > 0 and sigma >= 0.")
  }

  # Match the stationary mean and variance of the freight rate
  sigma_hat <- sqrt(
    2 * kappa * log1p(
      sigma^2 / (2 * kappa * theta_star^2)
    )
  )

  theta_hat_star <- (
    log(theta_star) - sigma_hat^2 / (4 * kappa)
  )

  parameters <- list(
    kappa_hat = kappa,
    theta_hat_star = theta_hat_star,
    sigma_hat = sigma_hat
  )

  parameters
}


# ------------------------------------------------------------
# A_func
# ------------------------------------------------------------

A_func <- function(tau, delta) {

  if (length(delta) != 1L || !is.finite(delta)) {
    stop("delta must be finite.")
  }

  if (abs(delta) < 1e-12) {
    return(tau)
  }

  value <- -expm1(-tau * delta) / delta

  value
}


# ------------------------------------------------------------
# discount_factor_func
# ------------------------------------------------------------

discount_factor_func <- function(tau, delta) {

  value <- exp(-tau * delta)

  value
}


# ------------------------------------------------------------
# expected_freight_g_func
# ------------------------------------------------------------

expected_freight_g_func <- function(X,
                                    tau,
                                    model_par) {

  if (any(!is.finite(X)) || any(X <= 0) || any(tau < 0)) {
    stop("X must be positive and tau non-negative.")
  }

  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat

  # Conditional mean of the logarithmic freight rate
  decay <- exp(-kappa * tau)

  conditional_mean_y <- (
    theta + (log(X) - theta) * decay
  )

  # Conditional variance of the logarithmic freight rate
  conditional_variance_y <- (
    sigma^2 * (-expm1(-2 * kappa * tau)) / (2 * kappa)
  )

  # Conditional expected freight rate (lognormal distribution)
  expected_freight <- exp(
    conditional_mean_y + 0.5 * conditional_variance_y
  )

  expected_freight
}


# ------------------------------------------------------------
# V_g_flow_func
# ------------------------------------------------------------

V_g_flow_func <- function(X,
                          time,
                          maturity,
                          theta_hat_star,
                          kappa_hat,
                          sigma_hat,
                          r) {

  if (maturity < time || any(X <= 0) || any(!is.finite(X))) {
    stop("Invalid freight rate or contract dates.")
  }

  time_to_mat <- maturity - time

  if (time_to_mat == 0) {
    return(rep(0, length(X)))
  }

  model_par <- list(
    theta_hat_star = theta_hat_star,
    kappa_hat = kappa_hat,
    sigma_hat = sigma_hat
  )

  # Empty vector for the discounted expected freight earnings
  out <- rep(
    NA_real_,
    length(X)
  )

  # Calculate the discounted freight flow for each spot rate
  for (i in seq_along(X)) {

    integrand <- function(tau) {

      discount_factor_func(tau, r) *
        expected_freight_g_func(
          X = X[i],
          tau = tau,
          model_par = model_par
        )
    }

    out[i] <- stats::integrate(
      f = integrand,
      lower = 0,
      upper = time_to_mat,
      rel.tol = 1e-9
    )$value
  }

  out
}


# ------------------------------------------------------------
# fair_tc_rate_g_func
# ------------------------------------------------------------

fair_tc_rate_g_func <- function(X,
                               time,
                               maturity,
                               theta_hat_star,
                               kappa_hat,
                               sigma_hat,
                               r) {

  if (maturity <= time) {
    stop("Maturity must be after valuation time.")
  }

  floating_value <- V_g_flow_func(
    X = X,
    time = time,
    maturity = maturity,
    theta_hat_star = theta_hat_star,
    kappa_hat = kappa_hat,
    sigma_hat = sigma_hat,
    r = r
  )

  fixed_rate <- floating_value /
    A_func(maturity - time, r)

  fixed_rate
}


# ------------------------------------------------------------
# ship_value_g_func
# ------------------------------------------------------------

ship_value_g_func <- function(X,
                              time,
                              scrap_time,
                              model_par) {

  days_in_year <- 360

  remaining_life <- scrap_time - time

  # Present value of freight earnings over remaining ship life
  freight_value <- V_g_flow_func(
    X = X,
    time = time,
    maturity = scrap_time,
    theta_hat_star = model_par$theta_hat_star,
    kappa_hat = model_par$kappa_hat,
    sigma_hat = model_par$sigma_hat,
    r = model_par$r
  )

  # Discounted scrap value
  discounted_scrap <- discount_factor_func(
    tau = remaining_life,
    delta = model_par$r
  ) * model_par$scrap_value

  value <- (
    days_in_year * freight_value +
      discounted_scrap
  )

  value
}


# ------------------------------------------------------------
# make_table_1_g
# ------------------------------------------------------------

make_table_1_g <- function(model_par, table_input) {

  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(model_par$kappa_hat),
    ncol = length(table_input$spot_rate_0)
  )

  # Calculate fair T/C rates for all parameter combinations
  for (i in seq_along(model_par$kappa_hat)) {

    for (j in seq_along(table_input$spot_rate_0)) {

      out[i, j] <- fair_tc_rate_g_func(
        X = table_input$spot_rate_0[j],
        time = table_input$time,
        maturity = table_input$maturity,
        theta_hat_star = model_par$theta_hat_star[i],
        kappa_hat = model_par$kappa_hat[i],
        sigma_hat = model_par$sigma_hat[i],
        r = model_par$r
      )
    }
  }

  # Add labels matching the structure of Table 1
  rownames(out) <- model_par$kappa_hat
  colnames(out) <- table_input$spot_rate_0

  out
}


# ------------------------------------------------------------
# make_table_2_g
# ------------------------------------------------------------

make_table_2_g <- function(model_par, table_input) {

  days_in_year <- 360

  # Empty vector for current fair T/C rates
  current_daily_tc_rates <- rep(
    NA_real_,
    length(table_input$spot_rate_0)
  )

  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(table_input$spot_rate_0),
    ncol = length(table_input$previously_fixed_rate)
  )


  # ----------------------------------------------------------
  # Calculate current fair T/C rates
  # ----------------------------------------------------------

  for (i in seq_along(table_input$spot_rate_0)) {

    current_daily_tc_rates[i] <- fair_tc_rate_g_func(
      X = table_input$spot_rate_0[i],
      time = table_input$time,
      maturity = table_input$maturity,
      theta_hat_star = model_par$theta_hat_star,
      kappa_hat = model_par$kappa_hat,
      sigma_hat = model_par$sigma_hat,
      r = model_par$r
    )
  }


  # ----------------------------------------------------------
  # Calculate values of previously entered T/C contracts
  # ----------------------------------------------------------

  for (i in seq_along(table_input$spot_rate_0)) {

    for (j in seq_along(table_input$previously_fixed_rate)) {

      out[i, j] <- (
        days_in_year *
          (current_daily_tc_rates[i] -
             table_input$previously_fixed_rate[j]) *
          A_func(
            table_input$maturity - table_input$time,
            model_par$r
          )
      ) / 1e6  # Convert USD to USD millions
    }
  }


  # ----------------------------------------------------------
  # Create final table
  # ----------------------------------------------------------

  colnames(out) <- table_input$previously_fixed_rate

  out <- data.frame(
    spot_rate_0 = table_input$spot_rate_0,
    current_daily_tc_rate = current_daily_tc_rates,
    out,
    check.names = FALSE
  )

  out
}

# ------------------------------------------------------------
# make_table_3_g
# ------------------------------------------------------------

make_table_3_g <- function(model_par, table_input) {

  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(table_input$spot_rate_0),
    ncol = length(table_input$remaining_ship_life)
  )

  # Calculate ship value for each freight rate and remaining life
  for (i in seq_along(table_input$spot_rate_0)) {

    for (j in seq_along(table_input$remaining_ship_life)) {

      ship_maturity <- (
        table_input$time +
          table_input$remaining_ship_life[j]
      )

      out[i, j] <- ship_value_g_func(
        X = table_input$spot_rate_0[i],
        time = table_input$time,
        scrap_time = ship_maturity,
        model_par = model_par
      ) / 1e6  # Convert USD to USD millions
    }
  }

  # Add table labels
  rownames(out) <- table_input$spot_rate_0
  colnames(out) <- table_input$remaining_ship_life

  out
}
