# ============================================================
# Run finite-difference examples from Løchte & De Giovanni
# ============================================================

# source("finite_differences_functions.R")
source("finite_differences_functions_optimized.R")

library(beepr)


model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 9000,

  # Speed of mean reversion
  kappa = 0.25,

  # Scrap value of the ship
  scrap_value = 1e5,

  # Freight-rate volatility
  sigma = 3000,

  # Crank-Nicolson weight
  alpha = 0.5

)


# ============================================================
# Table 8 / Figure 8 input
# ============================================================

table_8_input <- list(

  # Current daily spot freight rate
  spot_rate_0 = 5000,

  # Current time
  time = 0,

  # Maturity of purchase option
  maturity = 8,

  # Scrap date / remaining economic life of ship
  remaining_ship_life = 25

#   # Strike price at time 0
#   strike_at_0 = 102e6

)



## 
ship_value_func(X = table_8_input$spot_rate_0,
                time = table_8_input$time,
                scrap_time = table_8_input$remaining_ship_life,
                model_par = model_par)
