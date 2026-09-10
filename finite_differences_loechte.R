# This file implements the finite difference method in L&G

source("loechte_functions.R")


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

table_6_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    20000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike_at_0 = 102e6,

  # Freight rate volatility
  sigma = c(5000),
  
    # Previously fixed T/C rates
  previously_fixed_rate = c(
    19500,
    20000,
    22500,
    25000
  )

)

linear_strike <- function(table_input){
    table_input$strike_at_0 -
    (table_input$strike_at_0 - table_input$strike_at_mat) *
    (table_input$time / table_input$maturity)
}


# Defining the strike at maturity to be expected ship value at maturity at time t
strike_at_mat <- ship_value_func(X = table_6_input$spot_rate_0,
                                 time = table_6_input$maturity,
                                 scrap_time = table_6_input$remaining_ship_life,
                                 model_par = model_par)


# Finding X_min and X_max for the finite difference grid

# ------------------------------------------------------
# Conditional mean of X(T)
# ------------------------------------------------------
m_t_T <- function(model_par, table_input){
  table_input$spot_rate_0 * exp(-model_par$kappa * (table_input$maturity - table_input$time)) +
    model_par$theta_star * (1 - exp(-model_par$kappa 
        * (table_input$maturity - table_input$time)))
}

v_t_T <- function(model_par, table_input){
  model_par$sigma^2 / (2 * model_par$kappa) * 
    (1 - exp(-2 * model_par$kappa * (table_input$maturity - table_input$time)))
}

Q_norm <- function(x_bound_candidate, model_par, table_input){
  pnorm((x_bound_candidate - m_t_T(model_par, table_input)) / sqrt(v_t_T(model_par, table_input)))
}

m_t_T(model_par = model_par, table_input = table_6_input)
v_t_T(model_par = model_par, table_input = table_6_input)

Q_norm(x_bound_candidate = 0,
  model_par = model_par,
  table_input = table_6_input
)


model_par$sigma^2 / (2 * model_par$kappa) * 
  (1 - exp(-2 * model_par$kappa * (table_6_input$maturity - table_6_input$time)))