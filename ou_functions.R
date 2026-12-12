# ============================================================
# OU model: closed-form functions (Sections 3–4)
# Freight earnings, ship values, fair T/C rates, existing T/Cs
# and the European purchase option. Sourced by ou_simple_claims.R
# and ou_finite_differences.R.
# ============================================================
# ------------------------------------------------------------
# A_func
# ------------------------------------------------------------

A_func <- function(tau, delta) {
  (1 - exp(-tau * delta)) / delta
}


# ------------------------------------------------------------
# V_flow_func
# ------------------------------------------------------------

V_flow_func <- function(X,
                        time,
                        maturity,
                        theta_star,
                        kappa,
                        r) {
  
  time_to_mat <- maturity - time
  
  value <- (
    (X - theta_star) * A_func(time_to_mat, r + kappa) +
      theta_star * A_func(time_to_mat, r)
  )
  
  value
}


# ------------------------------------------------------------
# fair_tc_rate_func
# ------------------------------------------------------------

fair_tc_rate_func <- function(X,
                              time,
                              maturity,
                              theta_star,
                              kappa,
                              r) {
  
  floating_value <- V_flow_func(
    X = X,
    time = time,
    maturity = maturity,
    theta_star = theta_star,
    kappa = kappa,
    r = r
  )
  
  fixed_rate <- floating_value /
    A_func(maturity - time, r)
  
  fixed_rate
}


# ------------------------------------------------------------
# make_table_1
# ------------------------------------------------------------

make_table_1 <- function(model_par, table_input) {
  
  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(model_par$kappa),
    ncol = length(table_input$spot_rate_0)
  )
  
  # Calculate fair T/C rate for every combination
  # of kappa and current spot freight rate
  for (i in seq_along(model_par$kappa)) {
    
    for (j in seq_along(table_input$spot_rate_0)) {
       # nolint: trailing_whitespace_linter.
      out[i, j] <- fair_tc_rate_func(
        X = table_input$spot_rate_0[j],
        time = table_input$time,
        maturity = table_input$maturity,
        theta_star = model_par$theta_star,
        kappa = model_par$kappa[i],
        r = model_par$r
      )
    }
  }
  
  # Add labels matching the structure of Table 1
  rownames(out) <- model_par$kappa
  colnames(out) <- table_input$spot_rate_0
  
  out
}


# ------------------------------------------------------------
# make_table_2
# ------------------------------------------------------------

make_table_2 <- function(model_par, table_input) {
  
  days_in_year <- 360
  
  # Empty intermediate vector for current fair T/C rates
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
    
    current_daily_tc_rates[i] <- fair_tc_rate_func(
      X = table_input$spot_rate_0[i],
      time = table_input$time,
      maturity = table_input$maturity,
      theta_star = model_par$theta_star,
      kappa = model_par$kappa,
      r = model_par$r
    )
  }
  
  
  # ----------------------------------------------------------
  # Calculate value of previously entered T/C contracts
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
      ) / 1e6   # Convert USD to USD millions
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
# discount_factor_func
# ------------------------------------------------------------

discount_factor_func <- function(tau, delta) {
  exp(-tau * delta)
}


# ------------------------------------------------------------
# make_table_3
# ------------------------------------------------------------

make_table_3 <- function(model_par, table_input) {
  
  days_in_year <- 360
  
  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(table_input$spot_rate_0),
    ncol = length(table_input$remaining_ship_life)
  )
  
  
  # ----------------------------------------------------------
  # Calculate ship value
  # ----------------------------------------------------------
  
  for (i in seq_along(table_input$spot_rate_0)) {
    
    for (j in seq_along(table_input$remaining_ship_life)) {
      
      ship_maturity <- table_input$time +
        table_input$remaining_ship_life[j]
      
      out[i, j] <- (
        
        # Present value of future spot freight-rate cash flows
        days_in_year *
          V_flow_func(
            X = table_input$spot_rate_0[i],
            time = table_input$time,
            maturity = ship_maturity,
            theta_star = model_par$theta_star,
            kappa = model_par$kappa,
            r = model_par$r
          ) +
          
          # Present value of scrap value
          discount_factor_func(
            tau = table_input$remaining_ship_life[j],
            delta = model_par$r
          ) *
          model_par$scrap_value
        
      ) / 1e6  # Convert USD to USD millions
    }
  }
  
  
  # ----------------------------------------------------------
  # Add table labels
  # ----------------------------------------------------------
  
  rownames(out) <- table_input$spot_rate_0
  colnames(out) <- table_input$remaining_ship_life
  
  out
}


# ------------------------------------------------------------
# ship_value_func
# ------------------------------------------------------------

ship_value_func <- function(X,
                            time,
                            scrap_time,
                            model_par) {

  days_in_year <- 360

  remaining_life <- scrap_time - time

  value <- (
    days_in_year *
      V_flow_func(
        X = X,
        time = time,
        maturity = scrap_time,
        theta_star = model_par$theta_star,
        kappa = model_par$kappa,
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

# ------------------------------------------------------------
# simulate_ou_step_q
# ------------------------------------------------------------

simulate_ou_step_q <- function(X,
                               dt,
                               model_par) {

  conditional_mean <- (
    model_par$theta_star +
      (X - model_par$theta_star) *
        exp(-model_par$kappa * dt)
  )

  conditional_sd <- (
    model_par$sigma *
      sqrt(
        (1 - exp(-2 * model_par$kappa * dt)) /
          (2 * model_par$kappa)
      )
  )

  rnorm(
    n = 1,
    mean = conditional_mean,
    sd = conditional_sd
  )
}


# ------------------------------------------------------------
# expected_ship_value_func
# ------------------------------------------------------------

expected_ship_value_func <- function(T,
                                     model_par,
                                     figure_input) {

  days_in_year <- 360

  remaining_life <- (
    figure_input$scrap_time - T
  )

  expected_X_deviation <- (
    exp(
      -model_par$kappa *
        (T - figure_input$time)
    ) *
      (
        figure_input$spot_rate_0 -
          model_par$theta_star
      )
  )

  value <- (
    days_in_year *
      (
        expected_X_deviation *
          A_func(
            remaining_life,
            model_par$r + model_par$kappa
          ) +
          model_par$theta_star *
            A_func(
              remaining_life,
              model_par$r
            )
      ) +
      discount_factor_func(
        tau = remaining_life,
        delta = model_par$r
      ) *
      model_par$scrap_value
  )

  value
}


# ------------------------------------------------------------
# ship_value_sd_func
# ------------------------------------------------------------

ship_value_sd_func <- function(T,
                               model_par,
                               figure_input) {

  days_in_year <- 360

  remaining_life <- (
    figure_input$scrap_time - T
  )

  variance_X <- (
    model_par$sigma^2 /
      (2 * model_par$kappa) *
      (
        1 -
          exp(
            -2 *
              model_par$kappa *
              (T - figure_input$time)
          )
      )
  )

  # Muliply by days_in_year to convert from daily USD to annual USD
  # Because the Annuity factor A_func is in years.
  ship_value_sd <- (
    days_in_year *
      A_func(
        remaining_life,
        model_par$r + model_par$kappa
      ) *
      sqrt(variance_X)
  )

  ship_value_sd
}



# ------------------------------------------------------------
# make_table_4
# ------------------------------------------------------------

make_table_4 <- function(model_par, table_input) {
  
  days_in_year <- 360
  
  out <- matrix(
    NA_real_,
    nrow = length(table_input$spot_rate_0),
    ncol = length(model_par$sigma)
  )
  
  for (i in seq_along(table_input$spot_rate_0)) {
    
    for (j in seq_along(model_par$sigma)) {
      
      # Convert daily freight quantities to annualized quantities
      X_t <- days_in_year * table_input$spot_rate_0[i]
      theta_star <- days_in_year * model_par$theta_star
      sigma <- days_in_year * model_par$sigma[j]
      
      
      # ------------------------------------------------------
      # Conditional mean of X(T)
      # ------------------------------------------------------
      
      m_t_T <- (
        X_t *
          exp(
            -model_par$kappa *
              (table_input$maturity - table_input$time)
          ) +
        theta_star *
          (
            1 -
              exp(
                -model_par$kappa *
                  (table_input$maturity - table_input$time)
              )
          )
      )
      
      
      # ------------------------------------------------------
      # Conditional variance of X(T)
      # ------------------------------------------------------
      
      nu_t_T <- (
        sigma^2 /
          (2 * model_par$kappa) *
          (
            1 -
              exp(
                -2 * model_par$kappa *
                  (table_input$maturity - table_input$time)
              )
          )
      )
      
      
      # ------------------------------------------------------
      # Transformed strike
      # ------------------------------------------------------
      
      K_bar <- (
        table_input$strike +
          theta_star *
            (
              A_func(
                table_input$remaining_ship_life -
                  table_input$maturity,
                model_par$r + model_par$kappa
              ) -
              A_func(
                table_input$remaining_ship_life -
                  table_input$maturity,
                model_par$r
              )
            ) -
          discount_factor_func(
            tau = (
              table_input$remaining_ship_life -
                table_input$maturity
            ),
            delta = model_par$r
          ) *
            model_par$scrap_value
      ) /
        A_func(
          table_input$remaining_ship_life -
            table_input$maturity,
          model_par$r + model_par$kappa
        )
      
      
      # ------------------------------------------------------
      # Zeta
      # ------------------------------------------------------
      
      zeta <- (
        m_t_T - K_bar
      ) / sqrt(nu_t_T)
      
      
      # ------------------------------------------------------
      # Option value
      # ------------------------------------------------------
      
      out[i, j] <- (
        discount_factor_func(
          tau = table_input$maturity - table_input$time,
          delta = model_par$r
        ) *
          A_func(
            table_input$remaining_ship_life -
              table_input$maturity,
            model_par$r + model_par$kappa
          ) *
          sqrt(nu_t_T) *
          (
            zeta * pnorm(zeta) +
              dnorm(zeta)
          )
      ) / 1e6
    }
  }
  
  rownames(out) <- table_input$spot_rate_0
  colnames(out) <- model_par$sigma
  
  out
}