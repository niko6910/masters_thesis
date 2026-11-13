# ============================================================
# Table 4: European purchase-option values
# Geometric mean reversion, matched long-run moments
# ============================================================

source("ship_value_cn_geometric_original_notation.R")
source("european_tc_pop_cn_geometric.R")

# ------------------------------------------------------------
# Contract parameters
# ------------------------------------------------------------

spot_rates <- c(5000, 10000, 15000, 20000, 25000, 30000)
sigma_ou_values <- c(1000, 3000, 5000, 7000, 9000)

kappa <- 0.25
theta_ou <- 20000

# The European purchase option is a standalone option.
# The T/C rate is required by the combined valuation function,
# but it does not affect option_value_at_spot.
tc_rate_func <- function(t) 20000
strike_func <- function(t) 93e6

table_4_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  remaining_ship_life = 25
)

# ------------------------------------------------------------
# Store results
# ------------------------------------------------------------

table_4_g <- matrix(
  NA_real_,
  nrow = length(spot_rates),
  ncol = length(sigma_ou_values),
  dimnames = list(spot_rates, sigma_ou_values)
)

# ------------------------------------------------------------
# Calculate European option values
# ------------------------------------------------------------

for (s in seq_along(sigma_ou_values)) {

  sigma_ou <- sigma_ou_values[s]

  # Match the long-run mean and variance for EACH volatility.
  sigma_g <- sqrt(
    2 * kappa * log1p(
      sigma_ou^2 / (2 * kappa * theta_ou^2)
    )
  )
  theta_g_star <- log(theta_ou) - sigma_g^2 / (4 * kappa)

  model_par_g <- list(
    r = 0.05,
    kappa_hat = kappa,
    sigma_hat = sigma_g,
    theta_hat_star = theta_g_star,
    scrap_value = 5e6,
    alpha = 0.5
  )

  for (i in seq_along(spot_rates)) {

    table_4_input$spot_rate_0 <- spot_rates[i]

    result <- finite_difference_tc_pop_g_european(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func,
      table_input = table_4_input,
      model_par = model_par_g,
      I = 1800,
      J = 1000,
      I_ship = 1800,
      ship_terminal_method = "CN"
    )

    # Standalone option value, not the complete T/C-POP.
    table_4_g[i, s] <- result$option_value_at_spot / 1e6
  }
}

# ------------------------------------------------------------
# Table 4: USD millions
# ------------------------------------------------------------

print(round(table_4_g, 3))
