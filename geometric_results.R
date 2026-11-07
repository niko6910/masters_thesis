# ============================================================
# Geometric mean reversion: baseline valuation and Table 1
# ============================================================

source("geometric_functions.R")


# ------------------------------------------------------------
# Arithmetic OU reference parameters (under Q)
# ------------------------------------------------------------

r <- 0.05
kappa_ou <- 0.25
sigma_ou <- 5000
theta_star_ou <- 20000


# ------------------------------------------------------------
# Baseline geometric parameters: match stationary moments
# ------------------------------------------------------------

sigma_g_baseline <- sqrt(
  2 * kappa_ou * log1p(
    sigma_ou^2 / (2 * kappa_ou * theta_star_ou^2)
  )
)

theta_g_star_baseline <- log(theta_star_ou) -
  sigma_g_baseline^2 / (4 * kappa_ou)

model_par_g <- list(
  r = r,
  kappa_hat = kappa_ou,
  sigma_hat = sigma_g_baseline,
  theta_hat_star = theta_g_star_baseline,
  scrap_value = 5e6
)


# ------------------------------------------------------------
# Contract inputs
# ------------------------------------------------------------

input_g <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  scrap_time = 25
)


# ------------------------------------------------------------
# Baseline fair T/C rate and ship value (existing calculations)
# ------------------------------------------------------------

fair_tc_rate_g <- fair_tc_rate_g_func(
  X = input_g$spot_rate_0,
  time = input_g$time,
  maturity = input_g$maturity,
  theta_hat_star = model_par_g$theta_hat_star,
  kappa_hat = model_par_g$kappa_hat,
  sigma_hat = model_par_g$sigma_hat,
  r = model_par_g$r
)

ship_value_g <- ship_value_g_func(
  X = input_g$spot_rate_0,
  time = input_g$time,
  scrap_time = input_g$scrap_time,
  model_par = model_par_g
)

cat("\nBaseline fair T/C rate (USD/day):\n")
print(fair_tc_rate_g)

cat("\nBaseline ship value (USD millions):\n")
print(ship_value_g / 1e6)


# ============================================================
# Table 1: Fair T/C rates - two parameter specifications
# ============================================================

kappa_values <- c(0.10, 0.25, 0.50, 1.00, 2.00, 5.00, 10.00)

table_1_input <- list(
  spot_rate_0 = c(
    5000, 10000, 15000, 20000,
    25000, 30000, 35000, 40000
  ),
  time = 0,
  maturity = 5
)


# ------------------------------------------------------------
# A: Hold geometric theta* and sigma fixed at baseline values
# ------------------------------------------------------------

model_par_g_fixed <- list(
  r = r,
  kappa_hat = kappa_values,
  sigma_hat = rep(sigma_g_baseline, length(kappa_values)),
  theta_hat_star = rep(theta_g_star_baseline, length(kappa_values))
)

table_1_g_fixed <- make_table_1_g(
  model_par = model_par_g_fixed,
  table_input = table_1_input
)


# ------------------------------------------------------------
# B: Rematch geometric stationary mean and variance for each
#    kappa to the corresponding arithmetic OU model with
#    theta* = 20,000 and sigma = 5,000.
# ------------------------------------------------------------

sigma_g_matched <- sqrt(
  2 * kappa_values * log1p(
    sigma_ou^2 / (2 * kappa_values * theta_star_ou^2)
  )
)

theta_g_star_matched <- log(theta_star_ou) -
  sigma_g_matched^2 / (4 * kappa_values)

model_par_g_matched <- list(
  r = r,
  kappa_hat = kappa_values,
  sigma_hat = sigma_g_matched,
  theta_hat_star = theta_g_star_matched
)

table_1_g_matched <- make_table_1_g(
  model_par = model_par_g_matched,
  table_input = table_1_input
)


# ------------------------------------------------------------
# Validation: both specifications coincide at kappa = 0.25
# ------------------------------------------------------------

baseline_row <- which(kappa_values == kappa_ou)
stopifnot(
  isTRUE(all.equal(
    as.numeric(table_1_g_fixed[baseline_row, ]),
    as.numeric(table_1_g_matched[baseline_row, ]),
    tolerance = 1e-9
  ))
)


# ------------------------------------------------------------
# Print two separate matrices for later LaTeX formatting
# ------------------------------------------------------------

cat("\nTable 1A: Fixed geometric parameters (USD/day)\n")
print(round(table_1_g_fixed))

cat("\nTable 1B: Stationary moment matching by kappa (USD/day)\n")
print(round(table_1_g_matched))
