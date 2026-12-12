# ============================================================
# Simple claims under the OU model (Section 4)
# Tables 4.1-4.4, Table B.1 and Figure 4.1
# (table_1 = Table 4.2, table_2 = Table B.1, table_3 = Table 4.1,
#  table_4 = Table 4.3, table_5 = Table 4.4)
# ============================================================

# Load reusable valuation and replication functions
source("ou_functions.R")

# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = c(
    0.10,
    0.25,
    0.50,
    1.00,
    2.00,
    5.00,
    10.00
  )
)


# ------------------------------------------------------------
# Table 1 inputs
# ------------------------------------------------------------

table_1_input <- list(
  
  # Current daily spot freight rates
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
  
  # Current time
  time = 0,
  
  # 5-year time charter
  maturity = 5
)


# ------------------------------------------------------------
# Reproduce Table 1
# ------------------------------------------------------------

table_1 <- make_table_1(
  model_par = model_par,
  table_input = table_1_input
)

# Løchte reports whole daily USD values
table_1 <- round(table_1)

print(table_1)


# ============================================================
# Reproducing Table 2
# ============================================================


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25
)


# ------------------------------------------------------------
# Table 2 function
# ------------------------------------------------------------


# ------------------------------------------------------------
# Table 2 inputs
# ------------------------------------------------------------

table_2_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    20000,
    30000
  ),
  
  # Previously fixed T/C rates
  previously_fixed_rate = c(
    5000,
    10000,
    20000,
    30000
  ),
  
  # Current time
  time = 0,
  
  # 5-year time charter
  maturity = 5
)


# ------------------------------------------------------------
# Reproduce Table 2
# ------------------------------------------------------------

table_2 <- make_table_2(
  model_par = model_par,
  table_input = table_2_input
)


# Round current fair T/C rate to whole daily USD
table_2$current_daily_tc_rate <- round(
  table_2$current_daily_tc_rate
)

# Round contract values to 3 decimals (USD millions)
table_2[, -(1:2)] <- round(
  table_2[, -(1:2)],
  digits = 3
)

print(table_2)


# ============================================================
# Reproducing Table 3
# ============================================================

# Table 3 shows the value of a ship as a function of:
#   1) the current spot freight rate X(t), and
#   2) the remaining economic life of the ship.
#
# The ship value consists of:
#   - the present value of future spot freight-rate cash flows, and
#   - the discounted scrap value received at the end of the ship's life.
#
# Løchte assumes a scrap value of USD 5 million.


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# Table 3 function
# ------------------------------------------------------------


# ------------------------------------------------------------
# Table 3 inputs
# ------------------------------------------------------------

table_3_input <- list(
  
  # Current daily spot freight rates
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
  
  # Current time
  time = 0,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = c(
    5,
    10,
    15,
    20,
    25
  )
)


# ------------------------------------------------------------
# Reproduce Table 3
# ------------------------------------------------------------

table_3 <- make_table_3(
  model_par = model_par,
  table_input = table_3_input
)

# Round ship values to 3 decimals (USD millions)
table_3 <- round(
  table_3,
  digits = 3
)

print(table_3)


# ============================================================
# Reproducing Figure 1
# ============================================================

# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,

  # Speed of mean reversion
  kappa = 0.25,

  # Instantaneous volatility
  # Daily USD
  sigma = 5000,

  # Scrap value
  scrap_value = 5e6
)


# ------------------------------------------------------------
# Figure 1 inputs
# ------------------------------------------------------------

figure_1_input <- list(

  # Current spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # End of economic ship life
  scrap_time = 25,

  # Monthly time steps
  dt = 1 / 12,

  # Probability band
  confidence_level = 0.95,

  # Seed for reproducibility
  seed = 2026
)


# ------------------------------------------------------------
# Ship value function
# Equation (15)
# ------------------------------------------------------------


# ------------------------------------------------------------
# Exact OU transition under Q
# ------------------------------------------------------------


# ------------------------------------------------------------
# Expected ship value under Q
# Equation (16)
# ------------------------------------------------------------


# ------------------------------------------------------------
# Standard deviation of ship value under Q
# Equation (18)
# ------------------------------------------------------------


# ------------------------------------------------------------
# Create time grid
# ------------------------------------------------------------

time_grid <- seq(
  from = figure_1_input$time,
  to = figure_1_input$scrap_time,
  by = figure_1_input$dt
)

n_times <- length(time_grid)


# ------------------------------------------------------------
# Simulate freight-rate path under Q
# ------------------------------------------------------------

set.seed(figure_1_input$seed)

simulated_X <- rep(
  NA_real_,
  n_times
)

simulated_X[1] <- figure_1_input$spot_rate_0


for (i in 2:n_times) {

  simulated_X[i] <- simulate_ou_step_q(
    X = simulated_X[i - 1],
    dt = time_grid[i] - time_grid[i - 1],
    model_par = model_par
  )
}


# ------------------------------------------------------------
# Calculate simulated ship values
# ------------------------------------------------------------

simulated_ship_value <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  simulated_ship_value[i] <- ship_value_func(
    X = simulated_X[i],
    time = time_grid[i],
    scrap_time = figure_1_input$scrap_time,
    model_par = model_par
  )
}


# ------------------------------------------------------------
# Calculate expected ship values under Q
# ------------------------------------------------------------

expected_ship_value <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  expected_ship_value[i] <- expected_ship_value_func(
    T = time_grid[i],
    model_par = model_par,
    figure_input = figure_1_input
  )
}


# ------------------------------------------------------------
# Calculate ship-value standard deviation
# ------------------------------------------------------------

ship_value_sd <- rep(
  NA_real_,
  n_times
)


for (i in seq_along(time_grid)) {

  ship_value_sd[i] <- ship_value_sd_func(
    T = time_grid[i],
    model_par = model_par,
    figure_input = figure_1_input
  )
}


# ------------------------------------------------------------
# Calculate probability band
# ------------------------------------------------------------

z_value <- qnorm(
  1 -
    (1 - figure_1_input$confidence_level) / 2
)


lower_bound <- (
  expected_ship_value -
    z_value * ship_value_sd
)

upper_bound <- (
  expected_ship_value +
    z_value * ship_value_sd
)


# ------------------------------------------------------------
# Create plotting data
# ------------------------------------------------------------

figure_1_data <- data.frame(

  time = time_grid,

  spot_rate = simulated_X,

  simulated_ship_value =
    simulated_ship_value / 1e6,

  expected_ship_value =
    expected_ship_value / 1e6,

  lower_bound =
    lower_bound / 1e6,

  upper_bound =
    upper_bound / 1e6
)


# ------------------------------------------------------------
# Plot Figure 1 (Figure 4.1 in the thesis)
#
# Same design as the other thesis plots: base R, title above
# the plot, one-row legend below the x-axis label, colours from
# the colour guideline, 8 x 5 inches in Times.
# ------------------------------------------------------------

plot_figure_1 <- function(
  data,
  ylim = c(0, 120),
  title = NULL,
  show_legend = TRUE
) {

  # Colours from the colour guideline
  col_simulated <- "#59C1E1"   # Gard blue
  col_expected  <- "#002855"   # Navy
  col_band      <- "#DDEFF3"   # Iceberg blue (probability band)

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  par(
    mar = c(
      if (show_legend) 6.6 else 4.2,
      5.4,
      if (is.null(title)) 0.5 else 2.4,
      1.8
    ),
    mgp = c(2.3, 0.7, 0),
    cex.axis = 1.15
  )


  # ==========================================================
  # Empty plot
  # ==========================================================

  plot(
    NA,
    xlim = range(data$time),
    ylim = ylim,
    xlab = "",
    ylab = "",
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )


  # ==========================================================
  # Axes
  # ==========================================================

  x_ticks <- seq(0, 25, by = 5)

  y_ticks <- seq(ylim[1], ylim[2], by = 20)

  axis(side = 1, at = x_ticks)

  axis(side = 2, at = y_ticks, las = 1)


  # ==========================================================
  # Probability band (drawn first, behind the grid lines)
  # ==========================================================

  polygon(
    x = c(data$time, rev(data$time)),
    y = c(data$lower_bound, rev(data$upper_bound)),
    col = col_band,
    border = NA
  )


  # ==========================================================
  # Grid lines (including the ones at the top and right edges)
  # ==========================================================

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


  # ==========================================================
  # Curves
  # ==========================================================

  lines(
    data$time,
    data$simulated_ship_value,
    col = col_simulated,
    lwd = 1.8
  )

  lines(
    data$time,
    data$expected_ship_value,
    col = col_expected,
    lwd = 2.5
  )


  # ==========================================================
  # Axis labels and title
  # ==========================================================

  mtext(
    "Time (years)",
    side = 1,
    line = 2.7,
    cex = 1.1
  )

  mtext(
    "Ship value (USD million)",
    side = 2,
    line = 3.7,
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


  # ==========================================================
  # Legend: one row below the x-axis label
  # ==========================================================

  if (show_legend) {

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
      legend = c(
        "Simulated ship value   ",
        "Expected ship value   ",
        "95% probability band"
      ),
      col = c(col_simulated, col_expected, "grey75"),
      lty = c(1, 1, NA),
      lwd = c(1.8, 2.5, NA),
      pch = c(NA, NA, 22),        # square with a thin grey border
      pt.bg = c(NA, NA, col_band),
      pt.cex = 2.2,
      cex = 1,
      horiz = TRUE,
      bty = "n",
      seg.len = 1.8,
      x.intersp = 0.5,
      text.width = NA,
      xpd = NA
    )

  }

}


dir.create("figures", showWarnings = FALSE)

# Preview on screen
plot_figure_1(
  figure_1_data,
  title = "Simulated and expected ship value"
)

# Save Figure 1 as PDF
pdf(
  "figures/figure_1_ship_value.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_figure_1(
  figure_1_data,
  title = "Simulated and expected ship value"
)

dev.off()

# What we observe is that the probability band (not confidence interval) is
# very wide in the beginning, but narrows down as time progresses. This is
# because the uncertainty is very large in the beginning where the ship has
# a lot of future payments in the cashflow. As the ship approaches the end
# of its life, the uncertainty decreases because there are fewer future pay-
# ments and the scrap value becomes more certain.


# ============================================================
# Reproducing Table 4
# ============================================================

# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,

  # Speed of mean reversion
  kappa = 0.25,

  # Instantaneous freight-rate volatility
  # Daily USD
  sigma = c(
    1000,
    3000,
    5000,
    7000,
    9000
  ),

  # Scrap value of the ship
  scrap_value = 5e6

)


# ------------------------------------------------------------
# Table 4 function
# ------------------------------------------------------------


# ------------------------------------------------------------
# Table 4 inputs
# ------------------------------------------------------------

table_4_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike = 93e6

)

# ------------------------------------------------------------
# Reproduce Table 4
# ------------------------------------------------------------

table_4 <- make_table_4(
  model_par = model_par,
  table_input = table_4_input
)

# Round ship values to 3 decimals (USD millions)
table_4 <- round(
  table_4,
  digits = 3
)

print(table_4)


# ============================================================
# Reproducing Table 5
# ============================================================

# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,

  # Speed of mean reversion
  kappa = 0.25,

  # Instantaneous freight-rate volatility
  # Daily USD
  sigma = 5000,

  # Scrap value of the ship
  scrap_value = 5e6

)


# ------------------------------------------------------------
# Table 5 inputs
# ------------------------------------------------------------

table_5_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike = 93e6,

  
    # Previously fixed T/C rates
  previously_fixed_rate = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000
  )

)


# ------------------------------------------------------------
# Reproduce Table 5
# ------------------------------------------------------------

table_5_option <- make_table_4(
  model_par = model_par,
  table_input = table_5_input
)

# Round ship values to 3 decimals (USD millions)
table_5_option <- round(
  table_5_option,
  digits = 3
)

print(table_5_option)

# ------------------------------------------------------------
# Reproduce Table 2
# ------------------------------------------------------------

table_5_swap <- make_table_2(
  model_par = model_par,
  table_input = table_5_input
)

# Round current fair T/C rate to whole daily USD
table_5_swap$current_daily_tc_rate <- round(
  table_5_swap$current_daily_tc_rate
)

# Round contract values to 3 decimals (USD millions)
table_5_swap[, -(1:2)] <- round(
  table_5_swap[, -(1:2)],
  digits = 3
)

print(table_5_swap)

table_5 <- table_5_option + table_5_swap[,3:ncol(table_5_swap)] 

rownames(table_5) <- table_5_input$spot_rate_0


print(table_5)

