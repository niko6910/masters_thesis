
# ============================================================
# Geometric mean reversion extension
# Reusable valuation functions
# ============================================================

source("loechte_functions.R")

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

  if (any(!is.finite(X)) || any(X <= 0) ||
      maturity < time || kappa_hat <= 0 || sigma_hat < 0) {
    stop("Invalid parameters.")
  }

  time_to_mat <- maturity - time

  if (time_to_mat == 0) {
    return(rep(0, length(X)))
  }

  # Numerical integration for each spot freight rate
  value <- vapply(X, function(x) {

    integrand <- function(u) {

      b <- exp(-kappa_hat * (u - time))

      x^b * exp(
        -r * (u - time) +
          theta_hat_star * (1 - b) +
          sigma_hat^2 / (4 * kappa_hat) * (1 - b^2)
      )
    }

    integrate(
      integrand,
      lower = time,
      upper = maturity,
      rel.tol = 1e-9
    )$value

  }, numeric(1))

  value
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
    stop("Maturity must be greater than current time.")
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

  value <- (
    days_in_year *
      V_g_flow_func(
        X = X,
        time = time,
        maturity = scrap_time,
        theta_hat_star = model_par$theta_hat_star,
        kappa_hat = model_par$kappa_hat,
        sigma_hat = model_par$sigma_hat,
        r = model_par$r
      ) +
      discount_factor_func(
        tau = remaining_life,
        delta = model_par$r
      ) *
      model_par$scrap_value
  )

  value
}




# ============================================================
# Geometric mean reversion - Table functions
# ============================================================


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

  # Calculate fair T/C rate for each combination
  # of kappa and current spot freight rate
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

  # Calculate current fair T/C rates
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

  # Calculate value of existing T/C contracts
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
      ) / 1e6
    }
  }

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

  # Calculate ship values
  for (i in seq_along(table_input$spot_rate_0)) {

    for (j in seq_along(table_input$remaining_ship_life)) {

      ship_maturity <- table_input$time +
        table_input$remaining_ship_life[j]

      out[i, j] <- ship_value_g_func(
        X = table_input$spot_rate_0[i],
        time = table_input$time,
        scrap_time = ship_maturity,
        model_par = model_par
      ) / 1e6
    }
  }

  rownames(out) <- table_input$spot_rate_0
  colnames(out) <- table_input$remaining_ship_life

  out
}



