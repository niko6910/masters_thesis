# ============================================================
# Simple claims and the American T/C-POP under GMR
# (Sections 7.2-7.4)
# Table 7.1, Figure 7.1, Figure 7.2, Tables 7.2 and 7.3, and the
# band (7.13) in Section 7.2.1
# ============================================================

source("gmr_functions.R")
source("gmr_finite_differences.R")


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
# (same function as for OU, in american_plot_functions.R)
# ============================================================

source("american_plot_functions.R")


dir.create("figures", showWarnings = FALSE)

pdf(
  "figures/critical_freight_rate_curves_geometric.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_exercise_boundaries(
  fd_results,
  ylim = c(0, 50000),
  title = "Critical freight rates under GMR"
)

dev.off()

# Critical freight rate at t = 0 for each contracted T/C rate
sapply(fd_results, function(z) z$exercise_boundary[1])
# Critical freight rate at maturity (same for all rates)
sapply(fd_results, function(z) tail(z$exercise_boundary, 1))
# Expected at maturity: about 19,470 (first grid point where the GMR ship value at T exceeds 92.865m)




# ============================================================
# Check: grid boundaries for the American T/C-POP
# ============================================================

# (a) The fixed grid actually used for Table 6 / Figure 4
cat("\nFixed grid used (X_min, X_max):\n")
print(exp(range(fd_results[["20000"]]$Y)))
print(length(fd_results[["20000"]]$Y))   # should be J + 1 = 10001

# (b) What the p-rule from (5.4) would have given, with p = 1e-4
grid_check <- finite_difference_tc_pop_g(
  tc_rate_func = make_constant_tc_rate_func(20000),
  strike_func = strike_func,
  table_input = table_6_input,   # spot_rate_0 = 20000, maturity = 5
  model_par = model_par_g,
  option_type = "American",
  I = 100L,                      # the grid range does not depend on I, so keep it fast
  J = J,
  I_ship = I_ship,
  tail_prob = 1e-4               # no overrides: use the p-rule
)

cat("\np-rule grid with p = 1e-4 (X_min, X_max):\n")
print(exp(range(grid_check$Y)))

rm(grid_check)

## (c) Check the probability of being below the lower grid point at maturity

b <- exp(-0.25 * 5)
# OU
pnorm(19500, 20000 + b * (2323 - 20000), sqrt(5000^2 / 0.5 * (1 - b^2)))
# GMR
m <- b * log(2323) + (1 - b) * model_par_g$theta_hat_star
v <- model_par_g$sigma_hat^2 / 0.5 * (1 - b^2)
pnorm(log(19500), m, sqrt(v))

## (d) Check the probability of being above the upper grid point at maturity

b <- exp(-0.25 * 5)
mo <- 20000 + b * (28000 - 20000); so <- sqrt(5000^2 / 0.5 * (1 - b^2))
m <- b * log(28000) + (1 - b) * model_par_g$theta_hat_star
v <- model_par_g$sigma_hat^2 / 0.5 * (1 - b^2)
pnorm(c(19500, 10000), mo, so)          # OU: 0.340, 0.035
pnorm(log(c(19500, 10000)), m, sqrt(v)) # GMR: 0.404, 0.012



# ============================================================
# Figure: expected future freight rate under OU and GMR
#
# E_t[X(T)] under GMR can be written as
#   theta* (x / theta*)^B * exp{ s B (1 - B) },
#   B = exp(-kappa (T - t)),  s = sigma_g^2 / (4 kappa),
# while OU gives theta* + B (x - theta*).
#
# ============================================================

kappa_fig  <- 0.25
theta_fig  <- 20000
sigma_fig  <- 5000

# Matched GMR volatility
sigma_g_fig <- sqrt(
  2 * kappa_fig *
    log(1 + sigma_fig^2 / (2 * kappa_fig * theta_fig^2))
)

s_fig <- sigma_g_fig^2 / (4 * kappa_fig)

expected_ou <- function(x, tau) {
  B <- exp(-kappa_fig * tau)
  theta_fig + B * (x - theta_fig)
}

expected_gmr <- function(x, tau) {
  B <- exp(-kappa_fig * tau)
  theta_fig * (x / theta_fig)^B * exp(s_fig * B * (1 - B))
}

expected_gmr_no_boost <- function(x, tau) {
  B <- exp(-kappa_fig * tau)
  theta_fig * (x / theta_fig)^B
}


x_fig <- c(seq(1, 1000, by = 1), seq(1100, 40000, by = 100))


# ------------------------------------------------------------
# Colours from the colour guideline
# ------------------------------------------------------------

col_navy      <- "#002855"
col_gard_blue <- "#59C1E1"
col_orange    <- "#FF9B14"
col_maroon    <- "#CD2D50"


# ------------------------------------------------------------
# Shared plot settings (same as plot_case_1 / plot_case_2)
# ------------------------------------------------------------

setup_fig <- function(xlim, ylim, ylab, title = NULL, zero_line = FALSE) {

  par(
    mar = c(
      6.6,                              # room for the legend
      6.0,                              # wide tick labels (30,000)
      if (is.null(title)) 0.5 else 2.4,
      1.8
    ),
    mgp = c(2.3, 0.7, 0),
    cex.axis = 1.15
  )

  plot(
    NA,
    xlim = xlim,
    ylim = ylim,
    xlab = "",
    ylab = "",
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )

  x_ticks <- pretty(xlim, n = 8)
  x_ticks <- x_ticks[x_ticks >= xlim[1] & x_ticks <= xlim[2]]

  y_ticks <- pretty(ylim, n = 7)
  y_ticks <- y_ticks[y_ticks >= ylim[1] & y_ticks <= ylim[2]]

  axis(
    side = 1,
    at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE, trim = TRUE)
  )

  axis(
    side = 2,
    at = y_ticks,
    labels = format(y_ticks, big.mark = ",", scientific = FALSE, trim = TRUE),
    las = 1
  )

  # Grid lines, including the ones at the top and right edges
  usr <- par("usr")

  segments(
    x0 = usr[1], x1 = usr[2],
    y0 = y_ticks,
    col = "grey90",
    lwd = 0.5,
    xpd = TRUE
  )

  segments(
    x0 = x_ticks,
    y0 = usr[3], y1 = usr[4],
    col = "grey93",
    lwd = 0.5,
    xpd = TRUE
  )

  # Zero line
  if (zero_line) {
    abline(h = 0, col = "grey65", lwd = 1)
  }

  # Long-run mean
  abline(v = theta_fig, col = "grey65", lty = 2, lwd = 1)

  mtext(
    expression(paste("Current freight rate ", italic(x), " (USD/day)")),
    side = 1,
    line = 2.7,
    cex = 1.1
  )

  mtext(
    ylab,
    side = 2,
    line = 4.3,
    cex = 1.1
  )

  if (!is.null(title)) {
    mtext(
      title,
      side = 3,
      line = 0.8,
      cex = 1.35,
      font = 1
    )
  }

}


# One-row legend below the x-axis label, centred on the figure
legend_below <- function(legend, col, lty, lwd = 2.5) {

  usr <- par("usr")

  y_legend <- grconvertY(
    grconvertY(usr[3], "user", "inches") - 4.1 * par("csi"),
    "inches",
    "user"
  )

  legend(
    x = grconvertX(0.5, "ndc", "user"),
    y = y_legend,
    xjust = 0.5,
    yjust = 1,
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    cex = 1,
    horiz = TRUE,
    bty = "n",
    seg.len = 2.2,
    x.intersp = 0.5,
    text.width = NA,
    xpd = NA
  )

}


# ------------------------------------------------------------
# (a) Expected freight rate in five years
# ------------------------------------------------------------

pdf(
  "figures/gmr_expected_rate_levels.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

setup_fig(
  xlim = c(0, 40000),
  ylim = c(0, 30000),
  ylab = "Expected rate in 5 years (USD/day)",
  title = "Expected freight rate in five years"
)

lines(x_fig, expected_ou(x_fig, 5),
      col = col_navy, lwd = 2.5, lty = 1)

lines(x_fig, expected_gmr(x_fig, 5),
      col = col_orange, lwd = 2.5, lty = 1)

lines(x_fig, expected_gmr_no_boost(x_fig, 5),
      col = col_gard_blue, lwd = 2.5, lty = 2)

legend_below(
  legend = c(
    expression("OU"),
    expression("GMR"),
    expression(italic(x)^beta * (theta^"*")^{1 - beta})
  ),
  col = c(col_navy, col_orange, col_gard_blue),
  lty = c(1, 1, 2)
)

dev.off()


# ------------------------------------------------------------
# (b) Difference GMR minus OU for three horizons
# ------------------------------------------------------------

horizons_fig <- c(1, 5, 10)

horizon_cols <- c(
  col_gard_blue,   # 1 year
  col_navy,        # 5 years
  col_maroon       # 10 years
)

pdf(
  "figures/gmr_expected_rate_difference.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

setup_fig(
  xlim = c(5000, 40000),
  ylim = c(-2500, 500),
  ylab = "GMR minus OU (USD/day)",
  title = "Difference between GMR and OU",
  zero_line = TRUE
)

for (i in seq_along(horizons_fig)) {

  lines(
    x_fig,
    expected_gmr(x_fig, horizons_fig[i]) -
      expected_ou(x_fig, horizons_fig[i]),
    col = horizon_cols[i],
    lwd = 2.5,
    lty = 1
  )

}

legend_below(
  legend = c("1 year", "5 years", "10 years"),
  col = horizon_cols,
  lty = c(1, 1, 1)
)

dev.off()


# ------------------------------------------------------------
# Numbers for the text
# ------------------------------------------------------------

for (tau in horizons_fig) {

  d <- function(x) expected_gmr(x, tau) - expected_ou(x, tau)

  cat(
    "Horizon", tau,
    ": GMR above OU between",
    round(uniroot(d, c(100, theta_fig))$root),
    "and",
    round(uniroot(d, c(theta_fig, 2e5))$root),
    "| at theta*:", round(d(theta_fig)),
    "| at 5,000:", round(d(5000)),
    "\n"
  )

}

# Expected:
#   Horizon 1 : 14333 and 28527 | at theta*: 204 | at 5,000: -1454
#   Horizon 5 : 14059 and 27978 | at theta*: 242 | at 5,000: -2095
#   Horizon 10: 13944 and 27758 | at theta*:  89 | at 5,000:  -841













# ============================================================
# TEST
# Figure: GMR vs OU when the models are matched at a finite
# horizon H instead of in the long run
#
# For each current freight rate x, the GMR parameters are chosen
# such that the mean and variance of X(H) are the same as under OU:
#   v_H        = log(1 + Var_OU(H) / E_OU(H)^2)
#   s          = v_H / (2 (1 - B_H^2))
#   m_tilde_H  = log(E_OU(H)) - v_H / 2
#   theta_g    = (m_tilde_H - B_H log x) / (1 - B_H)
# Then E_GMR(T) = exp{ B log x + (1 - B) theta_g + s (1 - B^2) }.
# Each x therefore has its own GMR model.
# ============================================================

kappa_fig  <- 0.25
theta_fig  <- 20000
sigma_fig  <- 5000

H_match    <- 10          # matching horizon (years)


# ------------------------------------------------------------
# Expected freight rates
# ------------------------------------------------------------

expected_ou <- function(x, tau) {
  B <- exp(-kappa_fig * tau)
  theta_fig + B * (x - theta_fig)
}

variance_ou <- function(tau) {
  B <- exp(-kappa_fig * tau)
  sigma_fig^2 / (2 * kappa_fig) * (1 - B^2)
}

# GMR parameters matched at horizon H, for each x
match_gmr <- function(x, H = H_match) {
  B_H     <- exp(-kappa_fig * H)
  m_H     <- expected_ou(x, H)
  v_H     <- log(1 + variance_ou(H) / m_H^2)
  s       <- v_H / (2 * (1 - B_H^2))
  m_til_H <- log(m_H) - v_H / 2
  theta_g <- (m_til_H - B_H * log(x)) / (1 - B_H)
  list(s = s, theta_g = theta_g, sigma_g = sqrt(4 * kappa_fig * s))
}

expected_gmr_H <- function(x, tau, H = H_match) {
  p <- match_gmr(x, H)
  B <- exp(-kappa_fig * tau)
  exp(B * log(x) + (1 - B) * p$theta_g + p$s * (1 - B^2))
}

difference_H <- function(x, tau, H = H_match) {
  expected_gmr_H(x, tau, H) - expected_ou(x, tau)
}


# ------------------------------------------------------------
# Colours from the colour guideline
# ------------------------------------------------------------

col_navy      <- "#002855"
col_gard_blue <- "#59C1E1"
col_orange    <- "#FF9B14"
col_maroon    <- "#CD2D50"


# ------------------------------------------------------------
# Shared plot settings (as in the original script, with the
# x-axis label and the vertical dashed line as arguments)
# ------------------------------------------------------------

setup_fig <- function(xlim, ylim, ylab, xlab, vline,
                      title = NULL, zero_line = FALSE) {

  par(
    mar = c(
      6.6,
      6.0,
      if (is.null(title)) 0.5 else 2.4,
      1.8
    ),
    mgp = c(2.3, 0.7, 0),
    cex.axis = 1.15
  )

  plot(
    NA,
    xlim = xlim,
    ylim = ylim,
    xlab = "",
    ylab = "",
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )

  x_ticks <- pretty(xlim, n = 8)
  x_ticks <- x_ticks[x_ticks >= xlim[1] & x_ticks <= xlim[2]]

  y_ticks <- pretty(ylim, n = 7)
  y_ticks <- y_ticks[y_ticks >= ylim[1] & y_ticks <= ylim[2]]

  axis(
    side = 1,
    at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE, trim = TRUE)
  )

  axis(
    side = 2,
    at = y_ticks,
    labels = format(y_ticks, big.mark = ",", scientific = FALSE, trim = TRUE),
    las = 1
  )

  usr <- par("usr")

  segments(
    x0 = usr[1], x1 = usr[2],
    y0 = y_ticks,
    col = "grey90",
    lwd = 0.5,
    xpd = TRUE
  )

  segments(
    x0 = x_ticks,
    y0 = usr[3], y1 = usr[4],
    col = "grey93",
    lwd = 0.5,
    xpd = TRUE
  )

  if (zero_line) {
    abline(h = 0, col = "grey65", lwd = 1)
  }

  abline(v = vline, col = "grey65", lty = 2, lwd = 1)

  mtext(xlab, side = 1, line = 2.7, cex = 1.1)
  mtext(ylab, side = 2, line = 4.3, cex = 1.1)

  if (!is.null(title)) {
    mtext(title, side = 3, line = 0.8, cex = 1.35, font = 1)
  }

}


legend_below <- function(legend, col, lty, lwd = 2.5) {

  usr <- par("usr")

  y_legend <- grconvertY(
    grconvertY(usr[3], "user", "inches") - 4.1 * par("csi"),
    "inches",
    "user"
  )

  legend(
    x = grconvertX(0.5, "ndc", "user"),
    y = y_legend,
    xjust = 0.5,
    yjust = 1,
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    cex = 1,
    horiz = TRUE,
    bty = "n",
    seg.len = 2.2,
    x.intersp = 0.5,
    text.width = NA,
    xpd = NA
  )

}


# ------------------------------------------------------------
# (a) GMR minus OU against the current freight rate
#     (the difference is zero at the matching horizon itself)
# ------------------------------------------------------------

x_fig <- seq(5000, 40000, by = 100)

horizons_fig <- c(5, 15, 25)

horizon_cols <- c(
  col_gard_blue,   # 5 years
  col_navy,        # 15 years
  col_maroon       # 25 years
)

pdf(
  "figures/gmr_matched_H_difference_x.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

setup_fig(
  xlim = c(5000, 40000),
  ylim = c(-2000, 1500),
  ylab = "GMR minus OU (USD/day)",
  xlab = expression(paste("Current freight rate ", italic(x), " (USD/day)")),
  vline = theta_fig,
  title = paste0("Difference between GMR and OU, matched at ", H_match, " years"),
  zero_line = TRUE
)

for (i in seq_along(horizons_fig)) {

  lines(
    x_fig,
    difference_H(x_fig, horizons_fig[i]),
    col = horizon_cols[i],
    lwd = 2.5,
    lty = 1
  )

}

legend_below(
  legend = paste(horizons_fig, "years"),
  col = horizon_cols,
  lty = c(1, 1, 1)
)

dev.off()


# ------------------------------------------------------------
# (b) Expected freight rate at one horizon against the current
#     freight rate (as panel (a) in the original figure)
# ------------------------------------------------------------

tau_level <- 15            # horizon to show (after H_match)

x_level_fig <- c(seq(1, 1000, by = 1), seq(1100, 40000, by = 100))

pdf(
  "figures/gmr_matched_H_levels.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

setup_fig(
  xlim = c(0, 40000),
  ylim = c(0, 30000),
  ylab = paste0("Expected rate in ", tau_level, " years (USD/day)"),
  xlab = expression(paste("Current freight rate ", italic(x), " (USD/day)")),
  vline = theta_fig,
  title = paste0("Expected freight rate in ", tau_level,
                 " years, matched at ", H_match, " years")
)

lines(x_level_fig, expected_ou(x_level_fig, tau_level),
      col = col_navy, lwd = 2.5, lty = 1)

lines(x_level_fig, expected_gmr_H(x_level_fig, tau_level),
      col = col_orange, lwd = 2.5, lty = 1)

legend_below(
  legend = c("OU", "GMR"),
  col = c(col_navy, col_orange),
  lty = c(1, 1)
)

dev.off()


# ------------------------------------------------------------
# Numbers to look at
# ------------------------------------------------------------

for (x in c(5000, 10000, 20000, 30000, 40000)) {

  p <- match_gmr(x)

  cat(
    "x =", x,
    "| sigma_g =", round(p$sigma_g, 3),
    "| long-run mean =", round(exp(p$theta_g + p$s)),
    "| diff at 5, 10, 15, 25 years:",
    round(difference_H(x, c(5, 10, 15, 25))),
    "\n"
  )

}

# Expected (H_match = 10):
#   x = 5000  | sigma_g = 0.258 | long-run mean = 21011 | -1587  0  697  984
#   x = 10000 | sigma_g = 0.252 | long-run mean = 20223 |  -390  0  155  217
#   x = 20000 | sigma_g = 0.243 | long-run mean = 19904 |   173  0  -67  -94
#   x = 30000 | sigma_g = 0.234 | long-run mean = 20062 |   -99  0   43   60
#   x = 40000 | sigma_g = 0.225 | long-run mean = 20400 |  -732  0  279  390