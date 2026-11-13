# ============================================================
# Validate the geometric ship-value PDE against numerical
# integration (Table 3 of the geometric extension).
#
# Run in your project folder, alongside geometric_functions.R,
# loechte_functions.R, and ship_value_cn_geometric_original_notation.R.
# ============================================================

source("geometric_functions.R")
source("ship_value_cn_geometric_original_notation.R")

# ------------------------------------------------------------
# Baseline moment-matched geometric parameters
# ------------------------------------------------------------

r <- 0.05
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
  r = r,
  kappa_hat = kappa_ou,
  theta_hat_star = theta_g_star_baseline,
  sigma_hat = sigma_g_baseline,
  scrap_value = 5e6,
  alpha = 0.5
)

spot_rates <- c(5000, 10000, 15000, 20000,
                25000, 30000, 35000, 40000)
remaining_lives <- c(5, 10, 15, 20, 25)

# ------------------------------------------------------------
# Reproduce Table 3 using Crank--Nicolson
# ------------------------------------------------------------

cn_table <- matrix(
  NA_real_,
  nrow = length(spot_rates),
  ncol = length(remaining_lives),
  dimnames = list(spot_rates, remaining_lives)
)

integration_table <- cn_table

for (j in seq_along(remaining_lives)) {
  T_ship <- remaining_lives[j]

  # Solve ship PDE backwards from economic maturity to t = 0.
  # Store only the initial-time values for this table.
  result <- ship_value_cn_g(
    model_par = model_par_g,
    scrap_time = T_ship,
    time = 0,
    I = 1800,
    J = 1000,
    X_eval = spot_rates,
    store_surface = FALSE
  )

  cn_table[, j] <- result$value_at_spot / 1e6

  # Independent reference: existing numerical integration.
  integration_table[, j] <- ship_value_g_func(
    X = spot_rates,
    time = 0,
    scrap_time = T_ship,
    model_par = model_par_g
  ) / 1e6
}

cat("\nTable 3: Crank--Nicolson ship values (USD millions)\n")
print(round(cn_table, 3))

cat("\nDifference: CN minus integrate() (USD millions)\n")
print(round(cn_table - integration_table, 6))

max_error <- max(abs(cn_table - integration_table))
cat("\nMaximum absolute error (USD millions): ",
    signif(max_error, 6), "\n", sep = "")

# Suggested numerical tolerance: USD 5,000 (0.005 million).
if (max_error > 0.005) {
  warning("Maximum error exceeds USD 5,000. Check grid convergence.")
}

# ------------------------------------------------------------
# Example: retain the full surface for the 25-year ship.
# The final row must be exactly the scrap value.
# ------------------------------------------------------------

surface_25 <- ship_value_cn_g(
  model_par = model_par_g,
  scrap_time = 25,
  I = 1800,
  J = 1000,
  X_eval = 20000,
  store_surface = TRUE
)

cat("\nValue at X=20,000, t=0, 25-year ship (USD millions): ",
    round(surface_25$value_at_spot / 1e6, 6), "\n", sep = "")
cat("Terminal row equals USD 5 million: ",
    all(surface_25$value_matrix[nrow(surface_25$value_matrix), ] == 5e6),
    "\n", sep = "")

# Later, the ship-value vector at a selected date (e.g. t=5):
index_t5 <- which.min(abs(surface_25$time_grid - 5))
ship_values_t5 <- surface_25$value_matrix[index_t5, ]
# Each entry corresponds to a log-freight rate in surface_25$Y.




