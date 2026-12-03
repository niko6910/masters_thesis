# ============================================================
# Geometric mean reversion: Løchte & De Giovanni comparisons
# ============================================================

source("geometric_functions.R")
source("finite_differences_functions_geometric.R")


# ============================================================
# Model parameters
# ============================================================

kappa_ou <- 0.25
theta_ou <- 20000
sigma_ou <- 5000

matched <- match_geometric_parameters(
  kappa_ou,
  theta_ou,
  sigma_ou
)

model_par_g <- c(
  list(
    r = 0.05,
    scrap_value = 5e6,
    alpha = 0.5
  ),
  matched
)


# ============================================================
# Numerical settings
# ============================================================

# Common grid for all baseline GMR runs (European and American)
X_min_grid <- 1
X_max_grid <- 100000

I <- 1800L
J <- 10000L
I_ship <- 1200L

spot_rates <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000
)

fixed_rates <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000
)


# ============================================================
# Table 1: Fair T/C rates
# ============================================================

kappa_values <- c(
  0.10,
  0.25,
  0.50,
  1.00,
  2.00,
  5.00,
  10.00
)

table_1_input <- list(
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
  time = 0,
  maturity = 5
)


# ============================================================
# Table 1A: Fixed geometric parameters
# ============================================================

# Match at kappa = 0.25, then keep theta and sigma fixed

model_par_table_1A <- list(
  r = model_par_g$r,
  kappa_hat = kappa_values,
  theta_hat_star = rep(
    model_par_g$theta_hat_star,
    length(kappa_values)
  ),
  sigma_hat = rep(
    model_par_g$sigma_hat,
    length(kappa_values)
  )
)

table_1_g_A <- make_table_1_g(
  model_par = model_par_table_1A,
  table_input = table_1_input
)

cat("\nTABLE 1A: Fixed geometric parameters (USD/day)\n")
print(round(table_1_g_A))


# ============================================================
# Table 1B: Match parameters for each kappa
# ============================================================

matched_k <- match_geometric_parameters(
  kappa_values,
  theta_ou,
  sigma_ou
)

model_par_table_1B <- c(
  list(r = model_par_g$r),
  matched_k
)

table_1_g_B <- make_table_1_g(
  model_par = model_par_table_1B,
  table_input = table_1_input
)

cat("\nTABLE 1B: Matched geometric parameters (USD/day)\n")
print(round(table_1_g_B))


# ============================================================
# Table 2: Existing charter values
# ============================================================

table_2_input <- list(
  spot_rate_0 = c(
    5000,
    10000,
    20000,
    30000
  ),
  previously_fixed_rate = c(
    5000,
    10000,
    20000,
    30000
  ),
  time = 0,
  maturity = 5
)

table_2_g <- make_table_2_g(
  model_par = model_par_g,
  table_input = table_2_input
)

cat("\nTABLE 2: Existing charter values (USD millions)\n")
print(table_2_g)


# ============================================================
# Table 3: Ship values using finite differences
# ============================================================

table_3_input <- list(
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
  time = 0,
  remaining_ship_life = c(5, 10, 15, 20, 25)
)

table_3_g <- make_table_3_g(
  model_par = model_par_g,
  table_input = table_3_input,
  X_min_override = X_min_grid,
  X_max_override = X_max_grid,
  I = I_ship,
  J = J
)

cat("\nTABLE 3: Ship values by CN (USD millions)\n")
print(round(table_3_g, 3))


# ============================================================
# Figure 1: Simulated and expected ship value
# ============================================================

figure_1_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  scrap_time = 25,
  dt = 1 / 12,
  confidence_level = 0.95,
  seed = 2026
)


# ------------------------------------------------------------
# Ship-value surface
# ------------------------------------------------------------

ship_surface <- ship_value_cn_g(
  model_par = model_par_g,
  scrap_time = figure_1_input$scrap_time,
  time = figure_1_input$time,
  I = I_ship,
  J = J,
  X_eval = figure_1_input$spot_rate_0,
  store_surface = TRUE
)


# ------------------------------------------------------------
# Simulate logarithmic freight rate
# ------------------------------------------------------------

figure_time_grid <- seq(
  from = figure_1_input$time,
  to = figure_1_input$scrap_time,
  by = figure_1_input$dt
)

set.seed(figure_1_input$seed)

simulated_Y <- numeric(length(figure_time_grid))
simulated_Y[1L] <- log(figure_1_input$spot_rate_0)

for (i in 2:length(simulated_Y)) {

  dt_i <- figure_time_grid[i] - figure_time_grid[i - 1L]

  decay <- exp(
    -model_par_g$kappa_hat * dt_i
  )

  conditional_mean <- (
    model_par_g$theta_hat_star +
      (simulated_Y[i - 1L] - model_par_g$theta_hat_star) * decay
  )

  conditional_sd <- model_par_g$sigma_hat * sqrt(
    -expm1(-2 * model_par_g$kappa_hat * dt_i) /
      (2 * model_par_g$kappa_hat)
  )

  simulated_Y[i] <- stats::rnorm(
    n = 1L,
    mean = conditional_mean,
    sd = conditional_sd
  )
}


# ------------------------------------------------------------
# Conditional distribution of Y(t)
# ------------------------------------------------------------

elapsed <- figure_time_grid - figure_1_input$time

b <- exp(-model_par_g$kappa_hat * elapsed)

mean_y <- (
  model_par_g$theta_hat_star +
    (log(figure_1_input$spot_rate_0) - model_par_g$theta_hat_star) * b
)

sd_y <- model_par_g$sigma_hat * sqrt(
  -expm1(-2 * model_par_g$kappa_hat * elapsed) /
    (2 * model_par_g$kappa_hat)
)

z <- stats::qnorm(
  (1 + figure_1_input$confidence_level) / 2
)


# ------------------------------------------------------------
# Ship values and probability band
# ------------------------------------------------------------

figure_indices <- vapply(
  figure_time_grid,
  function(t) {
    which.min(abs(ship_surface$time_grid - t))
  },
  integer(1)
)

if (
  max(abs(ship_surface$time_grid[figure_indices] - figure_time_grid)) > 1e-9
) {
  stop("Choose I_ship so that all monthly Figure 1 dates are grid points (e.g. 1200).")
}

simulated_ship_value <- numeric(length(figure_time_grid))
lower_bound <- numeric(length(figure_time_grid))
upper_bound <- numeric(length(figure_time_grid))

for (i in seq_along(figure_time_grid)) {

  row_i <- ship_surface$value_matrix[figure_indices[i], ]

  simulated_ship_value[i] <- stats::approx(
    x = ship_surface$Y,
    y = row_i,
    xout = simulated_Y[i]
  )$y

  lower_bound[i] <- stats::approx(
    x = ship_surface$Y,
    y = row_i,
    xout = mean_y[i] - z * sd_y[i]
  )$y

  upper_bound[i] <- stats::approx(
    x = ship_surface$Y,
    y = row_i,
    xout = mean_y[i] + z * sd_y[i]
  )$y
}


# ------------------------------------------------------------
# Expected ship values
# ------------------------------------------------------------

expected_ship_value <- vapply(
  figure_time_grid,
  function(t) {

    discounted_flow <- V_g_flow_func(
      X = figure_1_input$spot_rate_0,
      time = figure_1_input$time,
      maturity = t,
      theta_hat_star = model_par_g$theta_hat_star,
      kappa_hat = model_par_g$kappa_hat,
      sigma_hat = model_par_g$sigma_hat,
      r = model_par_g$r
    )

    exp(model_par_g$r * (t - figure_1_input$time)) *
      (ship_surface$value_at_spot - 360 * discounted_flow)
  },
  numeric(1)
)


# ------------------------------------------------------------
# Plot Figure 1
# ------------------------------------------------------------

figure_1_g_data <- data.frame(
  time = figure_time_grid,
  simulated_ship_value = simulated_ship_value / 1e6,
  expected_ship_value = expected_ship_value / 1e6,
  lower_bound = lower_bound / 1e6,
  upper_bound = upper_bound / 1e6
)

if (requireNamespace("ggplot2", quietly = TRUE)) {

  figure_1_g <- ggplot2::ggplot(
    figure_1_g_data,
    ggplot2::aes(x = time)
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(
        ymin = lower_bound,
        ymax = upper_bound
      ),
      alpha = 0.2
    ) +
    ggplot2::geom_line(
      ggplot2::aes(
        y = simulated_ship_value,
        colour = "Simulated ship value"
      ),
      linewidth = 0.7
    ) +
    ggplot2::geom_line(
      ggplot2::aes(
        y = expected_ship_value,
        colour = "Expected ship value"
      ),
      linewidth = 1
    ) +
    ggplot2::labs(
      title = "Simulated and Expected Ship Value - Geometric OU",
      subtitle = "95% probability band under Q",
      x = "Time (years)",
      y = "Ship value (USD millions)",
      colour = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "top")

  dir.create("figures", showWarnings = FALSE)

  ggplot2::ggsave(
    filename = "figures/figure_1_ship_value_geometric.pdf",
    plot = figure_1_g,
    width = 8,
    height = 6
  )

} else {
  message("Install ggplot2 to save Figure 1 (figure_1_g_data is available).")
}


# ============================================================
# Table 4: European ship purchase option
# ============================================================

sigma_ou_values <- c(
  1000,
  3000,
  5000,
  7000,
  9000
)

table_4_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  remaining_ship_life = 25
)

table_4_g <- matrix(
  NA_real_,
  nrow = length(spot_rates),
  ncol = length(sigma_ou_values),
  dimnames = list(spot_rates, sigma_ou_values)
)

for (s in seq_along(sigma_ou_values)) {

  matched_s <- match_geometric_parameters(
    kappa_ou,
    theta_ou,
    sigma_ou_values[s]
  )

  par_s <- c(
    list(
      r = model_par_g$r,
      scrap_value = model_par_g$scrap_value,
      alpha = 0.5
    ),
    matched_s
  )

  res <- finite_difference_tc_pop_g(
    tc_rate_func = make_constant_tc_rate_func(20000),
    strike_func = function(t) 93e6,
    table_input = table_4_input,
    model_par = par_s,
    option_type = "European",
    include_tc_cashflows = FALSE,
    I = I,
    J = J,
    I_ship = I_ship,
    X_min_override = X_min_grid,
    X_max_override = X_max_grid
  )

  table_4_g[, s] <- stats::approx(
    x = res$Y,
    y = res$value_matrix[1L, ],
    xout = log(spot_rates)
  )$y / 1e6
}

cat("\nTABLE 4: European purchase option (USD millions)\n")
print(round(table_4_g, 3))


# ============================================================
# Table 5: Complete European T/C-POP
# ============================================================

table_5_g <- matrix(
  NA_real_,
  nrow = length(spot_rates),
  ncol = length(fixed_rates),
  dimnames = list(spot_rates, fixed_rates)
)

base_option <- finite_difference_tc_pop_g(
  tc_rate_func = make_constant_tc_rate_func(20000),
  strike_func = function(t) 93e6,
  table_input = table_4_input,
  model_par = model_par_g,
  option_type = "European",
  include_tc_cashflows = FALSE,
  I = I,
  J = J,
  I_ship = I_ship,
  X_min_override = X_min_grid,
  X_max_override = X_max_grid
)

option_values <- stats::approx(
  x = base_option$Y,
  y = base_option$value_matrix[1L, ],
  xout = log(spot_rates)
)$y

floating_flow <- V_g_flow_func(
  X = spot_rates,
  time = 0,
  maturity = 5,
  theta_hat_star = model_par_g$theta_hat_star,
  kappa_hat = model_par_g$kappa_hat,
  sigma_hat = model_par_g$sigma_hat,
  r = model_par_g$r
)

for (j in seq_along(fixed_rates)) {

  table_5_g[, j] <- (
    option_values +
      360 * (
        floating_flow -
          fixed_rates[j] * A_func(5, model_par_g$r)
      )
  ) / 1e6
}

cat("\nTABLE 5: Complete European T/C-POP (USD millions)\n")
print(round(table_5_g, 3))


# ============================================================
# Table 6 / Figure 4: American T/C-POP
# ============================================================

table_6_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 5,
  remaining_ship_life = 25,
  strike_at_0 = 102e6
)

# Keep the original arithmetic OU terminal strike.
strike_at_mat <- (
  360 * theta_ou * A_func(
    table_6_input$remaining_ship_life - table_6_input$maturity,
    model_par_g$r
  ) +
    exp(
      -model_par_g$r * (
        table_6_input$remaining_ship_life - table_6_input$maturity
      )
    ) * model_par_g$scrap_value
)

strike_func <- make_linear_strike_func(
  strike_at_0 = table_6_input$strike_at_0,
  strike_at_mat = strike_at_mat,
  maturity = table_6_input$maturity
)


# ============================================================
# Terminal strike: Geometric mean reversion
# ============================================================

ship_at_maturity <- ship_value_cn_g(
  model_par = model_par_g,
  scrap_time = table_6_input$remaining_ship_life,
  time = table_6_input$maturity,
  I = I_ship,
  J = J,
  X_eval = table_6_input$spot_rate_0,
  X_min_override = X_min_grid,
  X_max_override = X_max_grid,
  store_surface = FALSE
)

# strike_at_mat <- ship_at_maturity$value_at_spot

# strike_func <- make_linear_strike_func(
#   strike_at_0 = table_6_input$strike_at_0,
#   strike_at_mat = strike_at_mat,
#   maturity = table_6_input$maturity
# )

cat("\nGeometric terminal strike (USD millions):\n")
print(strike_at_mat / 1e6)


american_rates <- c(
  19500,
  20000,
  22500,
  25000,
  30000
)

fd_results <- lapply(
  american_rates,
  function(rate) {

    finite_difference_tc_pop_g(
      tc_rate_func = make_constant_tc_rate_func(rate),
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par_g,
      option_type = "American",
      I = I,
      J = J,
      I_ship = I_ship,
      X_min_override = X_min_grid,
      X_max_override = X_max_grid
    )
  }
)

names(fd_results) <- as.character(american_rates)

cat("\nAMERICAN: Values at X=20,000 (USD millions)\n")

print(
  sapply(fd_results, function(z) z$value_at_spot / 1e6)
)


# ------------------------------------------------------------
# Table 6: Contract values at selected spot rates
# ------------------------------------------------------------

table_6_spots <- c(
  2000,
  5000,
  10000,
  15000,
  20000,
  25000,
  30000
)

table_6_g <- sapply(
  fd_results,
  function(z) {
    stats::approx(
      x = z$Y,
      y = z$value_matrix[1L, ],
      xout = log(table_6_spots)
    )$y / 1e6
  }
)

rownames(table_6_g) <- as.character(table_6_spots)

cat("\nTABLE 6: American T/C-POP values (USD millions)\n")
print(round(table_6_g, 3))


# ============================================================
# Table 6: European T/C-POP values
# ============================================================

fd_results_european <- lapply(
  american_rates,
  function(rate) {

    finite_difference_tc_pop_g(
      tc_rate_func = make_constant_tc_rate_func(rate),
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par_g,
      option_type = "European",
      I = I,
      J = J,
      I_ship = I_ship,
      X_min_override = X_min_grid,
      X_max_override = X_max_grid
    )
  }
)

names(fd_results_european) <- as.character(american_rates)


table_6_g_european <- sapply(
  fd_results_european,
  function(z) {

    stats::approx(
      x = z$Y,
      y = z$value_matrix[1L, ],
      xout = log(table_6_spots)
    )$y / 1e6

  }
)

rownames(table_6_g_european) <- as.character(table_6_spots)

cat("\nTABLE 6: European T/C-POP values (USD millions)\n")

print(round(table_6_g_european, 3))


# ============================================================
# Table 6: Early-exercise premium
# ============================================================

table_6_g_premium <- (
  table_6_g - table_6_g_european
)

cat("\nTABLE 6: Early-exercise premium (USD millions)\n")

print(round(table_6_g_premium, 3))



# ============================================================
# Table 6: Optimal exercise decisions at t = 0
# ============================================================

table_6_exercise_g <- sapply(
  fd_results,
  function(z) {

    j <- sapply(
      table_6_spots,
      function(x) {
        which.min(abs(z$Y - log(x)))
      }
    )

    as.integer(z$exercise_indicator[1L, j])
  }
)

rownames(table_6_exercise_g) <- as.character(table_6_spots)

cat("\nTABLE 6: Exercise decisions (1 = exercise, 0 = continue)\n")

print(table_6_exercise_g)



# ============================================================
# Figure 4: Critical freight-rate curves
# ============================================================

plot_exercise_boundaries_g <- function(
  results,
  title = "Critical Freight Rate Curves - Geometric Mean Reversion",
  ylim = c(0, 55000)
) {

  curve_cols <- c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3",
    "#A6D854"
  )

  curve_cols <- rep(
    curve_cols,
    length.out = length(results)
  )

  par(
    mar = c(4.2, 6.2, 3.5, 1.5),
    mgp = c(2.2, 0.7, 0)
  )


  # ==========================================================
  # Empty plot
  # ==========================================================

  plot(
    NA,
    xlim = range(results[[1]]$time_grid),
    ylim = ylim,
    xlab = "",
    ylab = "",
    main = title,
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )


  # ==========================================================
  # Axes
  # ==========================================================

  axis(
    side = 1,
    at = seq(
      min(results[[1]]$time_grid),
      max(results[[1]]$time_grid),
      by = 1
    )
  )

  y_ticks <- seq(
    ylim[1],
    ylim[2],
    by = 5000
  )

  axis(
    side = 2,
    at = y_ticks,
    labels = format(
      y_ticks,
      big.mark = ",",
      scientific = FALSE
    ),
    las = 1
  )

  mtext(
    "Time (years)",
    side = 1,
    line = 2.4
  )

  mtext(
    "Critical freight rate (USD/day)",
    side = 2,
    line = 4.6
  )


  # ==========================================================
  # Grid lines
  # ==========================================================

  abline(
    h = y_ticks[y_ticks > ylim[1] & y_ticks < ylim[2]],
    col = "grey90",
    lty = 1
  )


  # ==========================================================
  # Exercise boundary curves
  # ==========================================================

  for (i in seq_along(results)) {

    lines(
      x = results[[i]]$time_grid,
      y = results[[i]]$exercise_boundary,
      col = curve_cols[i],
      lwd = 2.5
    )

  }


  # ==========================================================
  # Legend
  # ==========================================================

  legend(
    "topright",
    legend = paste0(
      "T/C rate = ",
      format(
        as.numeric(names(results)),
        big.mark = ",",
        scientific = FALSE
      )
    ),
    col = curve_cols,
    lwd = 2.5,
    bty = "n",
    inset = 0.02
  )
}


dir.create("figures", showWarnings = FALSE)

pdf(
  "figures/critical_freight_rate_curves_geometric.pdf",
  width = 8,
  height = 5
)

plot_exercise_boundaries_g(fd_results)

dev.off()

# Critical freight rate at t = 0 for each contracted T/C rate
sapply(fd_results, function(z) z$exercise_boundary[1])
# Critical freight rate at maturity (same for all rates)
sapply(fd_results, function(z) tail(z$exercise_boundary, 1))
# Expected at maturity: about 19,470 (first grid point where the GMR ship value at T exceeds 92.865m)


# ============================================================
# Bermudan example: Case 1 (uncomment to run)
# ============================================================

# case_1_input <- list(
#   spot_rate_0 = 20000,
#   time = 0,
#   maturity = 15,
#   remaining_ship_life = 25,
#   exercise_times = c(5, 10, 15),
#   exercise_strikes = c(44e6, 44e6, 24e6)
# )
#
# case_1_rate <- function(t) {
#   if (t < 5) 27450 else if (t < 10) 22600 else 19750
# }
#
# case_1_result <- finite_difference_tc_pop_g(
#   tc_rate_func = case_1_rate,
#   table_input = case_1_input,
#   model_par = model_par_g,
#   option_type = "Bermudan",
#   I = 1800L,
#   J = 1000L,
#   I_ship = 1200L,
#   X_min_override = 1000,
#   X_max_override = 100000
# )
