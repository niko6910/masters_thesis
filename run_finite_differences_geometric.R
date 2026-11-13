
# ============================================================
# European T/C-POP under geometric mean reversion
# ============================================================

source("finite_difference_tc_pop_geometric.R")


# ------------------------------------------------------------
# Contract inputs
# ------------------------------------------------------------

table_input_g <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  remaining_ship_life = 25
)


# ------------------------------------------------------------
# Contracted T/C rate and strike
# ------------------------------------------------------------

tc_rate_func <- function(t) {
  20000
}

strike_func <- function(t) {
  95e6
}


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par_g <- list(
  r = 0.05,
  kappa_hat = kappa_ou,
  sigma_hat = sigma_g_baseline,
  theta_hat_star = theta_g_star_baseline,
  scrap_value = 5e6,
  alpha = 0.5
)


# ------------------------------------------------------------
# Run finite differences
# ------------------------------------------------------------

fd_g_european <- finite_difference_tc_pop_g(
  tc_rate_func = tc_rate_func,
  strike_func = strike_func,
  table_input = table_input_g,
  model_par = model_par_g,
  option_type = "European",
  I = 600,
  J = 500
)


# ------------------------------------------------------------
# Contract value at t = 0 (USD millions)
# ------------------------------------------------------------

fd_g_european$value_at_spot / 1e6








# Compare original numerical integration with quadrature

test_X <- c(5000, 20000, 40000)

original_values <- ship_value_g_func(
  X = test_X,
  time = 5,
  scrap_time = 25,
  model_par = model_par_g
)

quadrature_values <- .ship_value_g_quad(
  X = test_X,
  time = 5,
  scrap_time = 25,
  model_par = model_par_g,
  quadrature = .gauss_legendre_g(20)
)

data.frame(
  X = test_X,
  original = original_values / 1e6,
  quadrature = quadrature_values / 1e6,
  difference = (quadrature_values - original_values) / 1e6
)
