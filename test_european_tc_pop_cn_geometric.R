# ============================================================
# European geometric T/C-POP: two-stage CN and validation
# Run from project directory containing the three R files.
# ============================================================

source("geometric_functions.R")
source("ship_value_cn_geometric_original_notation.R")
source("european_tc_pop_cn_geometric.R")

# Match long-run mean and variance with arithmetic OU baseline.
kappa_ou <- 0.25
sigma_ou <- 5000
theta_star_ou <- 20000

sigma_g_baseline <- sqrt(
  2 * kappa_ou * log1p(
    sigma_ou^2 / (2 * kappa_ou * theta_star_ou^2)
  )
)
theta_g_star_baseline <- log(theta_star_ou) -
  sigma_g_baseline^2 / (4 * kappa_ou)

model_par_g <- list(
  r = 0.05,
  kappa_hat = kappa_ou,
  sigma_hat = sigma_g_baseline,
  theta_hat_star = theta_g_star_baseline,
  scrap_value = 5e6,
  alpha = 0.5
)

table_input_g <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  # This is the ABSOLUTE end of economic life (year 25).
  remaining_ship_life = 25
)

# Illustrative contract parameters; replace with Table 6 values.
tc_rate_func <- function(t) 20000
strike_func <- function(t) 95e6

# ------------------------------------------------------------
# First approach: ship at maturity from CN, then European CN.
# ------------------------------------------------------------
result_cn_ship <- finite_difference_tc_pop_g_european(
  tc_rate_func = tc_rate_func,
  strike_func = strike_func,
  table_input = table_input_g,
  model_par = model_par_g,
  I = 900,
  J = 500,
  I_ship = 1800,
  ship_terminal_method = "CN"
)

# ------------------------------------------------------------
# Same option grid, but terminal ship value from integrate().
# This isolates the impact of the CN ship-value approximation.
# ------------------------------------------------------------
result_exact_ship <- finite_difference_tc_pop_g_european(
  tc_rate_func = tc_rate_func,
  strike_func = strike_func,
  table_input = table_input_g,
  model_par = model_par_g,
  I = 900,
  J = 500,
  ship_terminal_method = "integrate"
)

cat("\nEuropean values (USD millions):\n")
print(data.frame(
  ship_terminal_method = c("CN", "integrate"),
  purchase_option = c(result_cn_ship$option_value_at_spot,
                      result_exact_ship$option_value_at_spot) / 1e6,
  tc_cashflows = c(result_cn_ship$tc_value_at_spot,
                   result_exact_ship$tc_value_at_spot) / 1e6,
  complete_contract = c(result_cn_ship$value_at_spot,
                        result_exact_ship$value_at_spot) / 1e6
))

cat("\nDifference from using CN ship values (USD):\n")
print(result_cn_ship$value_at_spot - result_exact_ship$value_at_spot)

# ------------------------------------------------------------
# Independent reference: direct one-dimensional expectation.
# E^Q_t[(ship(X(T),T)-K)^+] discounted to t.
# This uses the known NORMAL law of Y(T).
# ------------------------------------------------------------

t0 <- table_input_g$time
T_option <- table_input_g$maturity
T_ship <- table_input_g$remaining_ship_life
x0 <- table_input_g$spot_rate_0
kappa <- model_par_g$kappa_hat
sigma <- model_par_g$sigma_hat
theta <- model_par_g$theta_hat_star
r <- model_par_g$r

tau <- T_option - t0
m_y <- theta + (log(x0) - theta) * exp(-kappa * tau)
sd_y <- sigma * sqrt((1 - exp(-2 * kappa * tau)) / (2 * kappa))

expected_payoff <- integrate(
  function(z) {
    x_T <- exp(m_y + sd_y * z)
    ship_T <- ship_value_g_func(
      X = x_T,
      time = T_option,
      scrap_time = T_ship,
      model_par = model_par_g
    )
    pmax(ship_T - strike_func(T_option), 0) * dnorm(z)
  },
  lower = -8,
  upper = 8,
  rel.tol = 1e-6,
  subdivisions = 500L
)$value

option_direct <- exp(-r * tau) * expected_payoff

# Existing T/C value from discounted expected floating earnings
# minus the deterministic contracted rate.
floating_flow <- V_g_flow_func(
  X = x0,
  time = t0,
  maturity = T_option,
  theta_hat_star = theta,
  kappa_hat = kappa,
  sigma_hat = sigma,
  r = r
)
fixed_flow <- integrate(
  function(u) {
    vapply(u, function(s) {
      exp(-r * (s - t0)) * tc_rate_func(s)
    }, numeric(1))
  },
  lower = t0,
  upper = T_option
)$value

tc_direct <- 360 * (floating_flow - fixed_flow)

cat("\nDirect-integration reference (USD millions):\n")
print(c(
  purchase_option = option_direct,
  tc_cashflows = tc_direct,
  complete_contract = option_direct + tc_direct
) / 1e6)

cat("\nCN-versus-direct error (USD):\n")

print(c(
  option = result_cn_ship$option_value_at_spot - option_direct,
  tc = result_cn_ship$tc_value_at_spot - tc_direct,
  total = result_cn_ship$value_at_spot - option_direct - tc_direct
))

# Next tests: increase I, J, I_ship and widen n_sd (6 to 7).




# ============================================================
# Convergence analysis
# ============================================================

grid_settings <- data.frame(
  I = c(450, 900, 1800, 1800),
  J = c(500, 500, 500, 1000),
  I_ship = c(1800, 1800, 1800, 1800)
)

convergence_results <- data.frame()

for (i in seq_len(nrow(grid_settings))) {

  result <- finite_difference_tc_pop_g_european(
    tc_rate_func = tc_rate_func,
    strike_func = strike_func,
    table_input = table_input_g,
    model_par = model_par_g,
    I = grid_settings$I[i],
    J = grid_settings$J[i],
    I_ship = grid_settings$I_ship[i],
    n_sd = 6,
    ship_terminal_method = "CN"
  )

  convergence_results <- rbind(
    convergence_results,
    data.frame(
      I = grid_settings$I[i],
      J = grid_settings$J[i],
      I_ship = grid_settings$I_ship[i],
      option_value = result$option_value_at_spot / 1e6,
      contract_value = result$value_at_spot / 1e6,
      error_USD = result$value_at_spot -
        (option_direct + tc_direct)
    )
  )
}

print(convergence_results)

