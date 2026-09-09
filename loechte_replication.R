# ============================================================
# Løchte & De Giovanni replication setup
# Reproducing Table 1
# ============================================================


# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Continuous-time annuity factor
A_func <- function(tau, delta) {
  (1 - exp(-tau * delta)) / delta
}


# Value of receiving the floating spot freight rate continuously
# from time t until maturity T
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


# Fair fixed time-charter rate
# Equation (13) obtained by setting the fixed-leg value equal
# to the floating freight-rate value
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
# Table 1 replication function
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
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = c(
    0.10,
    0.25,
    0.50,
    1.00,
    2.00,
    5.00,
    10.00
  )
)


# ------------------------------------------------------------
# Table 1 inputs
# ------------------------------------------------------------

table_1_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000,
    35000,
    40000
  ),
  
  # Current time
  time = 0,
  
  # 5-year time charter
  maturity = 5
)


# ------------------------------------------------------------
# Reproduce Table 1
# ------------------------------------------------------------

table_1 <- make_table_1(
  model_par = model_par,
  table_input = table_1_input
)

# Løchte reports whole daily USD values
table_1 <- round(table_1)

print(table_1)




# ============================================================
# Reproducing Table 2
# ============================================================


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25
)


# ------------------------------------------------------------
# Table 2 function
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
# Table 2 inputs
# ------------------------------------------------------------

table_2_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    20000,
    30000
  ),
  
  # Previously fixed T/C rates
  previously_fixed_rate = c(
    5000,
    10000,
    20000,
    30000
  ),
  
  # Current time
  time = 0,
  
  # 5-year time charter
  maturity = 5
)


# ------------------------------------------------------------
# Reproduce Table 2
# ------------------------------------------------------------

table_2 <- make_table_2(
  model_par = model_par,
  table_input = table_2_input
)


# Round current fair T/C rate to whole daily USD
table_2$current_daily_tc_rate <- round(
  table_2$current_daily_tc_rate
)

# Round contract values to 3 decimals (USD millions)
table_2[, -(1:2)] <- round(
  table_2[, -(1:2)],
  digits = 3
)

print(table_2)




# ============================================================
# Reproducing Table 3
# ============================================================

# Table 3 shows the value of a ship as a function of:
#   1) the current spot freight rate X(t), and
#   2) the remaining economic life of the ship.
#
# The ship value consists of:
#   - the present value of future spot freight-rate cash flows, and
#   - the discounted scrap value received at the end of the ship's life.
#
# Løchte assumes a scrap value of USD 5 million.


# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Continuous-time discount factor
discount_factor_func <- function(tau, delta) {
  exp(-tau * delta)
}


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25,
  
  # Scrap value of the ship
  scrap_value = 5e6
)


# ------------------------------------------------------------
# Table 3 function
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
# Table 3 inputs
# ------------------------------------------------------------

table_3_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000,
    35000,
    40000
  ),
  
  # Current time
  time = 0,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = c(
    5,
    10,
    15,
    20,
    25
  )
)


# ------------------------------------------------------------
# Reproduce Table 3
# ------------------------------------------------------------

table_3 <- make_table_3(
  model_par = model_par,
  table_input = table_3_input
)

# Round ship values to 3 decimals (USD millions)
table_3 <- round(
  table_3,
  digits = 3
)

print(table_3)




# ============================================================
# Reproducing Figure 1
# ============================================================

library(ggplot2)


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,

  # Speed of mean reversion
  kappa = 0.25,

  # Instantaneous volatility
  # Daily USD
  sigma = 5000,

  # Scrap value
  scrap_value = 5e6
)


# ------------------------------------------------------------
# Figure 1 inputs
# ------------------------------------------------------------

figure_1_input <- list(

  # Current spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # End of economic ship life
  scrap_time = 25,

  # Monthly time steps
  dt = 1 / 12,

  # Probability band
  confidence_level = 0.95,

  # Seed for reproducibility
  seed = 2026
)


# ------------------------------------------------------------
# Ship value function
# Equation (15)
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
# Exact OU transition under Q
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
# Expected ship value under Q
# Equation (16)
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
# Standard deviation of ship value under Q
# Equation (18)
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
# Create time grid
# ------------------------------------------------------------

time_grid <- seq(
  from = figure_1_input$time,
  to = figure_1_input$scrap_time,
  by = figure_1_input$dt
)

n_times <- length(time_grid)


# ------------------------------------------------------------
# Simulate freight-rate path under Q
# ------------------------------------------------------------

set.seed(figure_1_input$seed)

simulated_X <- rep(
  NA_real_,
  n_times
)

simulated_X[1] <- figure_1_input$spot_rate_0


for (i in 2:n_times) {

  simulated_X[i] <- simulate_ou_step_q(
    X = simulated_X[i - 1],
    dt = time_grid[i] - time_grid[i - 1],
    model_par = model_par
  )
}


# ------------------------------------------------------------
# Calculate simulated ship values
# ------------------------------------------------------------

simulated_ship_value <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  simulated_ship_value[i] <- ship_value_func(
    X = simulated_X[i],
    time = time_grid[i],
    scrap_time = figure_1_input$scrap_time,
    model_par = model_par
  )
}


# ------------------------------------------------------------
# Calculate expected ship values under Q
# ------------------------------------------------------------

expected_ship_value <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  expected_ship_value[i] <- expected_ship_value_func(
    T = time_grid[i],
    model_par = model_par,
    figure_input = figure_1_input
  )
}


# ------------------------------------------------------------
# Calculate ship-value standard deviation
# ------------------------------------------------------------

ship_value_sd <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  ship_value_sd[i] <- ship_value_sd_func(
    T = time_grid[i],
    model_par = model_par,
    figure_input = figure_1_input
  )
}


# ------------------------------------------------------------
# Calculate probability band
# ------------------------------------------------------------

z_value <- qnorm(
  1 -
    (1 - figure_1_input$confidence_level) / 2
)


lower_bound <- (
  expected_ship_value -
    z_value * ship_value_sd
)

upper_bound <- (
  expected_ship_value +
    z_value * ship_value_sd
)


# ------------------------------------------------------------
# Create plotting data
# ------------------------------------------------------------

figure_1_data <- data.frame(

  time = time_grid,

  spot_rate = simulated_X,

  simulated_ship_value =
    simulated_ship_value / 1e6,

  expected_ship_value =
    expected_ship_value / 1e6,

  lower_bound =
    lower_bound / 1e6,

  upper_bound =
    upper_bound / 1e6
)


# ------------------------------------------------------------
# Plot Figure 1
# ------------------------------------------------------------

figure_1 <- ggplot(
  figure_1_data,
  aes(x = time)
) +

  geom_ribbon(
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    alpha = 0.20
  ) +

  geom_line(
    aes(
      y = simulated_ship_value,
      colour = "Simulated ship value"
    ),
    linewidth = 0.7
  ) +

  geom_line(
    aes(
      y = expected_ship_value,
      colour = "Expected ship value"
    ),
    linewidth = 1
  ) +

  scale_x_continuous(
    breaks = seq(
      figure_1_input$time,
      figure_1_input$scrap_time,
      by = 5
    )
  ) +

  scale_y_continuous(
    labels = function(x) {
      paste0("$", x, "m")
    }
  ) +

  labs(
    title = "Simulated and Expected Ship Value",
    subtitle = paste0(
      figure_1_input$confidence_level * 100,
      "% probability band under Q"
    ),
    x = "Time (years)",
    y = "Ship value",
    colour = NULL
  ) +

  theme_minimal(
    base_size = 12
  ) + 

  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    legend.position = "top",
    panel.grid.minor = element_blank()
  )


print(figure_1)

# What we observe is that the probability band (not confidence interval) is
# very wide in the beginning, but narrows down as time progresses. This is
# because the uncertainty is very large in the beginning where the ship has
# a lot of future payments in the cashflow. As the ship approaches the end
# of its life, the uncertainty decreases because there are fewer future pay-
# ments and the scrap value becomes more certain.







# ============================================================
# Reproducing Table 4
# ============================================================

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Continuous-time discount factor
discount_factor_func <- function(tau, delta) {
  exp(-tau * delta)
}


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25,
  
  # Scrap value of the ship
  scrap_value = 5e6

)


# ------------------------------------------------------------
# Table 4 function
# ------------------------------------------------------------

make_table_4 <- function(model_par, table_input) {
  
  days_in_year <- 360
  
  out <- matrix(
    NA_real_,
    nrow = length(table_input$spot_rate_0),
    ncol = length(table_input$sigma)
  )
  
  for (i in seq_along(table_input$spot_rate_0)) {
    
    for (j in seq_along(table_input$sigma)) {
      
      # Convert daily freight quantities to annualized quantities
      X_t <- days_in_year * table_input$spot_rate_0[i]
      theta_star <- days_in_year * model_par$theta_star
      sigma <- days_in_year * table_input$sigma[j]
      
      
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
  colnames(out) <- table_input$sigma
  
  out
}


# ------------------------------------------------------------
# Table 4 inputs
# ------------------------------------------------------------

table_4_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike = 93e6,

  # Freight rate volatility
  sigma = c(
    1000,
    3000,
    5000,
    7000,
    9000
  )

)


# ------------------------------------------------------------
# Reproduce Table 4
# ------------------------------------------------------------

table_4 <- make_table_4(
  model_par = model_par,
  table_input = table_4_input
)

# Round ship values to 3 decimals (USD millions)
table_4 <- round(
  table_4,
  digits = 3
)

print(table_4)





# ============================================================
# Reproducing Table 5
# ============================================================

# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Continuous-time discount factor
discount_factor_func <- function(tau, delta) {
  exp(-tau * delta)
}


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25,
  
  # Scrap value of the ship
  scrap_value = 5e6

)


# ------------------------------------------------------------
# Table 5 inputs
# ------------------------------------------------------------

table_5_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike = 93e6,

  # Freight rate volatility
  sigma = c(5000),
  
    # Previously fixed T/C rates
  previously_fixed_rate = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  )

)


# ------------------------------------------------------------
# Reproduce Table 5
# ------------------------------------------------------------

table_5_option <- make_table_4(
  model_par = model_par,
  table_input = table_5_input
)

# Round ship values to 3 decimals (USD millions)
table_5_option <- round(
  table_5_option,
  digits = 3
)

print(table_5_option)

# ------------------------------------------------------------
# Reproduce Table 2
# ------------------------------------------------------------

table_5_swap <- make_table_2(
  model_par = model_par,
  table_input = table_5_input
)

# Round current fair T/C rate to whole daily USD
table_5_swap$current_daily_tc_rate <- round(
  table_5_swap$current_daily_tc_rate
)

# Round contract values to 3 decimals (USD millions)
table_5_swap[, -(1:2)] <- round(
  table_5_swap[, -(1:2)],
  digits = 3
)

print(table_5_swap)

table_5 <- table_5_option + table_5_swap[,3:ncol(table_5_swap)] 

rownames(table_5) <- table_5_input$spot_rate_0


print(table_5)


