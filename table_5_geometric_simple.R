# ============================================================
# Table 5: European time charter with purchase option
# Geometric mean reversion, matched long-run moments
# ============================================================

source("ship_value_cn_geometric_original_notation.R")
source("european_tc_pop_cn_geometric.R")

# ------------------------------------------------------------
# Contract parameters
# ------------------------------------------------------------

spot_rates  <- c(5000, 10000, 15000, 20000, 25000, 30000)
fixed_rates <- c(5000, 10000, 15000, 20000, 25000, 30000)

kappa <- 0.25
theta_ou <- 20000
sigma_ou <- 5000                  # Baseline volatility (USD/day)
baseline_tc_rate <- 20000         # Rate used for the six PDE valuations

tc_rate_func <- function(t) baseline_tc_rate
strike_func  <- function(t) 93e6

table_5_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  remaining_ship_life = 25
)

# ------------------------------------------------------------
# Match long-run mean and variance (sigma_ou = 5000)
# ------------------------------------------------------------

sigma_g <- sqrt(
  2 * kappa * log1p(sigma_ou^2 / (2 * kappa * theta_ou^2))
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

# ------------------------------------------------------------
# Store results
# ------------------------------------------------------------

table_5_g <- matrix(
  NA_real_,
  nrow = length(spot_rates),
  ncol = length(fixed_rates),
  dimnames = list(spot_rates, fixed_rates)
)

# PV of one USD/day of contracted freight for the five-year T/C
annuity_factor <- (1 - exp(-model_par_g$r *
  (table_5_input$maturity - table_5_input$time))) / model_par_g$r

# ------------------------------------------------------------
# Calculate complete European T/C-POP values
# ------------------------------------------------------------

for (i in seq_along(spot_rates)) {

  table_5_input$spot_rate_0 <- spot_rates[i]

  result <- finite_difference_tc_pop_g_european(
    tc_rate_func = tc_rate_func,
    strike_func = strike_func,
    table_input = table_5_input,
    model_par = model_par_g,
    I = 1800,
    J = 1000,
    I_ship = 1800,
    ship_terminal_method = "CN"
  )

  # The fixed rate only affects the charter component.
  # Reprice all fixed rates from the contract valued at USD 20,000/day.
  table_5_g[i, ] <- (
    result$value_at_spot -
      360 * (fixed_rates - baseline_tc_rate) * annuity_factor
  ) / 1e6
}

# ------------------------------------------------------------
# Table 5: USD millions
# ------------------------------------------------------------

print(round(table_5_g, 3))
