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




# ============================================================
# Table 2: Value of existing T/C contracts
# ============================================================

table_2_input <- list(
  spot_rate_0 = c(
    5000, 10000, 20000, 30000
  ),
  previously_fixed_rate = c(
    5000, 10000, 20000, 30000
  ),
  time = 0,
  maturity = 5
)


# ------------------------------------------------------------
# Calculate Table 2
# ------------------------------------------------------------

table_2_g <- make_table_2_g(
  model_par = model_par_g,
  table_input = table_2_input
)


# ------------------------------------------------------------
# Round results for presentation
# ------------------------------------------------------------

table_2_g$current_daily_tc_rate <- round(
  table_2_g$current_daily_tc_rate,
  digits = 0
)

table_2_g[, -(1:2)] <- round(
  table_2_g[, -(1:2)],
  digits = 3
)


# ------------------------------------------------------------
# Print Table 2
# ------------------------------------------------------------

cat("\nTable 2: Value of existing T/C contracts\n")
print(table_2_g)




# ============================================================
# Table 3: Ship values under geometric mean reversion
# ============================================================

table_3_input <- list(
  spot_rate_0 = c(
    5000, 10000, 15000, 20000,
    25000, 30000, 35000, 40000
  ),
  time = 0,
  remaining_ship_life = c(5, 10, 15, 20, 25)
)


# ------------------------------------------------------------
# Calculate Table 3
# ------------------------------------------------------------

table_3_g <- make_table_3_g(
  model_par = model_par_g,
  table_input = table_3_input
)


# ------------------------------------------------------------
# Print results (USD millions)
# ------------------------------------------------------------

cat("\nTable 3: Ship values under geometric mean reversion\n")
print(round(table_3_g, digits = 3))






# ============================================================
# Geometric mean reversion: Reproducing Figure 1
# ============================================================

library(ggplot2)

source("geometric_functions.R")


# ------------------------------------------------------------
# Model parameters (baseline moment matching)
# ------------------------------------------------------------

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
  scrap_value = 5e6
)


# ------------------------------------------------------------
# Figure inputs
# ------------------------------------------------------------

figure_1_g_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  scrap_time = 25,
  dt = 1 / 12,
  confidence_level = 0.95,
  seed = 2026
)


# ============================================================
# Expected future ship value under Q
# ============================================================

# E_0[V_g^ship(X(T), T; scrap_time)]
#
# The expectation is calculated using expected future
# freight earnings conditional on the initial spot rate.

expected_ship_value_g_func <- function(
    T,
    model_par,
    figure_input
) {

  if (T >= figure_input$scrap_time) {
    return(model_par$scrap_value)
  }

  kappa <- model_par$kappa_hat
  sigma <- model_par$sigma_hat
  theta <- model_par$theta_hat_star
  r <- model_par$r

  x0 <- figure_input$spot_rate_0
  t0 <- figure_input$time

  integrand <- function(u) {

    tau <- u - t0

    b <- exp(-kappa * tau)

    # Conditional mean of Y(u) given Y(0)
    mean_y <- theta +
      (log(x0) - theta) * b

    # Conditional variance of Y(u)
    var_y <- sigma^2 / (2 * kappa) *
      (1 - b^2)

    # Expected freight rate E_0[X(u)]
    expected_x <- exp(mean_y + 0.5 * var_y)

    exp(-r * (u - T)) * expected_x
  }

  freight_value <- integrate(
    integrand,
    lower = T,
    upper = figure_input$scrap_time,
    rel.tol = 1e-9
  )$value

  remaining_life <- figure_input$scrap_time - T

  360 * freight_value +
    exp(-r * remaining_life) * model_par$scrap_value
}


# ============================================================
# Create time grid
# ============================================================

time_grid <- seq(
  from = figure_1_g_input$time,
  to = figure_1_g_input$scrap_time,
  by = figure_1_g_input$dt
)

n_times <- length(time_grid)


# ============================================================
# Simulate logarithmic freight rate under Q
# ============================================================

set.seed(figure_1_g_input$seed)

simulated_Y <- rep(
  NA_real_,
  n_times
)

simulated_Y[1] <- log(
  figure_1_g_input$spot_rate_0
)


# Exact OU transition for Y(t)
for (i in 2:n_times) {

  dt <- time_grid[i] - time_grid[i - 1]

  kappa <- model_par_g$kappa_hat
  sigma <- model_par_g$sigma_hat
  theta <- model_par_g$theta_hat_star

  b <- exp(-kappa * dt)

  conditional_mean <- theta +
    (simulated_Y[i - 1] - theta) * b

  conditional_sd <- sqrt(
    sigma^2 / (2 * kappa) *
      (1 - b^2)
  )

  simulated_Y[i] <- conditional_mean +
    conditional_sd * rnorm(1)
}


# Transform back to actual spot freight rates
simulated_X <- exp(simulated_Y)


# ============================================================
# Calculate simulated ship values
# ============================================================

simulated_ship_value <- rep(
  NA_real_,
  n_times
)

for (i in seq_along(time_grid)) {

  simulated_ship_value[i] <- ship_value_g_func(
    X = simulated_X[i],
    time = time_grid[i],
    scrap_time = figure_1_g_input$scrap_time,
    model_par = model_par_g
  )
}


# ============================================================
# Calculate expected ship values under Q
# ============================================================

expected_ship_value <- rep(
  NA_real_,
  n_times
)

for (i in seq_along(time_grid)) {

  expected_ship_value[i] <- expected_ship_value_g_func(
    T = time_grid[i],
    model_par = model_par_g,
    figure_input = figure_1_g_input
  )
}


# ============================================================
# Calculate conditional distribution of X(t)
# ============================================================

kappa <- model_par_g$kappa_hat
sigma <- model_par_g$sigma_hat
theta <- model_par_g$theta_hat_star

tau <- time_grid - figure_1_g_input$time

b <- exp(-kappa * tau)

# Conditional mean and variance of log freight rate
mean_y <- theta +
  (log(figure_1_g_input$spot_rate_0) - theta) * b

var_y <- sigma^2 / (2 * kappa) *
  (1 - b^2)

sd_y <- sqrt(var_y)


# ============================================================
# Calculate 95% probability band for X(t)
# ============================================================

alpha <- 1 - figure_1_g_input$confidence_level

z_lower <- qnorm(alpha / 2)
z_upper <- qnorm(1 - alpha / 2)

# Lognormal quantiles
lower_X <- exp(mean_y + z_lower * sd_y)
upper_X <- exp(mean_y + z_upper * sd_y)


# ============================================================
# Transform quantiles into ship-value probability band
# ============================================================

lower_bound <- rep(
  NA_real_,
  n_times
)

upper_bound <- rep(
  NA_real_,
  n_times
)

for (i in seq_along(time_grid)) {

  lower_bound[i] <- ship_value_g_func(
    X = lower_X[i],
    time = time_grid[i],
    scrap_time = figure_1_g_input$scrap_time,
    model_par = model_par_g
  )

  upper_bound[i] <- ship_value_g_func(
    X = upper_X[i],
    time = time_grid[i],
    scrap_time = figure_1_g_input$scrap_time,
    model_par = model_par_g
  )
}


# ============================================================
# Create plotting data
# ============================================================

figure_1_g_data <- data.frame(
  time = time_grid,
  spot_rate = simulated_X,
  simulated_ship_value = simulated_ship_value / 1e6,
  expected_ship_value = expected_ship_value / 1e6,
  lower_bound = lower_bound / 1e6,
  upper_bound = upper_bound / 1e6
)


# ------------------------------------------------------------
# Choose Y-axis limits
# ------------------------------------------------------------

y_max <- ceiling(
  max(
    figure_1_g_data$upper_bound,
    figure_1_g_data$simulated_ship_value,
    figure_1_g_data$expected_ship_value
  ) / 20
) * 20


# ============================================================
# Plot Figure 1 under geometric mean reversion
# ============================================================

figure_1_g <- ggplot(
  figure_1_g_data,
  aes(x = time)
) +

  geom_ribbon(
    aes(
      ymin = lower_bound,
      ymax = upper_bound
    ),
    fill = "grey65",
    alpha = 0.30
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

  scale_colour_manual(
    values = c(
      "Simulated ship value" = "#00AFC4",
      "Expected ship value" = "#F8766D"
    )
  ) +

  scale_x_continuous(
    breaks = seq(
      figure_1_g_input$time,
      figure_1_g_input$scrap_time,
      by = 5
    )
  ) +

  scale_y_continuous(
    limits = c(0, y_max),
    breaks = seq(0, y_max, by = 20),
    labels = function(x) paste0("$", x, "m")
  ) +

  labs(
    title = "Simulated and Expected Ship Value",
    subtitle = paste0(
      figure_1_g_input$confidence_level * 100,
      "% probability band under Q - Geometric mean reversion"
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


print(figure_1_g)


# ============================================================
# Save figure
# ============================================================

dir.create(
  "figures",
  showWarnings = FALSE,
  recursive = TRUE
)

ggsave(
  filename = "figures/figure_1_ship_value_geometric.pdf",
  plot = figure_1_g,
  width = 8,
  height = 6
)

