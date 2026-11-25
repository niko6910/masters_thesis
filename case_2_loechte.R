# ============================================================
# Run finite-difference examples from Løchte & De Giovanni
# ============================================================

# source("finite_differences_functions.R")
source("finite_differences_functions_optimized.R")

library(beepr)



case_2_input <- list(

  spot_rate_0 = 9000,

  time = 0,

  maturity = 8,

  remaining_ship_life = 25,

  exercise_start_time = 3,

  extension_times = c(
  5,
  6,
  7
  )
)

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 9000,

  # Speed of mean reversion
  kappa = 0.05,

  # Scrap value of the ship
  scrap_value = 1e6,

  # Freight-rate volatility
  sigma = 3000,

  # Crank-Nicolson weight
  alpha = 0.5

)

ship_value_func(X = case_2_input$spot_rate_0,
                time = case_2_input$time,
                scrap_time = case_2_input$remaining_ship_life,
                model_par = model_par)



tc_rate_func <- function(t) {

  if (t < 1) {

    15000

  } else if (t < 2) {

    15000

  } else if (t < 3) {

    11000

  } else if (t < 4) {

    10000

  } else if (t < 5) {

    10000

  } else if (t < 6) {

    13000

  } else if (t < 7) {

    13500

  } else {

    14000

  }

}


strike_times <- 3:8

strike_jpy <- c(
  2.70,
  2.57,
  2.44,
  2.31,
  2.18,
  2.05
) * 1e9


usd_jpy <- 110

strike_usd <- strike_jpy / usd_jpy


strike_func <- function(t) {

  K_3 <- strike_usd[1]

  K_8 <- strike_usd[6]

  K_3 +
    (K_8 - K_3) *
    ((t - 3) / (8 - 3))

}

strike_func(3) / 1e6
strike_func(8) / 1e6


# case_2_no_extension <- finite_difference_tc_pop(

#   tc_rate_func = tc_rate_func,

#   strike_func = strike_func,

#   table_input = case_2_input,

#   model_par = model_par,

#   option_type = "American",

#   I = 2880L,

#   J = 10000L,

#   tail_prob = 0.000001

# #   X_min_override = 0,

# #   X_max_override = 25000

# )

# beep(sound = 4)


# case_2_no_extension$x_min
# case_2_no_extension$x_max


# # ============================================================
# # Figure 9 - lower curve only
# # American purchase option from t = 3
# # No extension / exit options
# # ============================================================

# plot(
#   case_2_no_extension$time_grid,
#   case_2_no_extension$exercise_boundary,
#   type = "l",
#   lwd = 2.5,
#   xlim = c(0, 8),
#   ylim = c(0, 7000),
#   xlab = "Time (years)",
#   ylab = "Critical freight rate (USD/day)",
#   main = "Critical Freight Rate for Exercise",
#   xaxt = "n",
#   yaxt = "n"
# )

# axis(
#   side = 1,
#   at = 0:8
# )

# axis(
#   side = 2,
#   at = seq(
#     0,
#     7000,
#     by = 1000
#   ),
#   las = 1
# )

# grid(
#   nx = NULL,
#   ny = NULL,
#   lty = 1,
#   lwd = 0.5,
#   col = "grey90"
# )

# abline(
#   v = 3,
#   lty = 2,
#   col = "grey60"
# )






# ============================================================
# Case 2 WITH extension options
# ============================================================

case_2_with_extension_input <- case_2_input

case_2_with_extension <- finite_difference_tc_pop(

  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_with_extension_input,

  model_par = model_par,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)


# ============================================================
# Case 2 WITHOUT extension options
# ============================================================

case_2_without_extension_input <- case_2_input

case_2_without_extension_input$extension_times <- NULL

case_2_without_extension <- finite_difference_tc_pop(

  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_without_extension_input,

  model_par = model_par,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)

beep(sound = 4)

# ============================================================
# Recreate Figure 9
# ============================================================

# Extension stopping points
stop_idx <- which(
  !is.na(case_2_with_extension$stop_boundary)
)

stop_times <- case_2_with_extension$time_grid[
  stop_idx
]

stop_values <- case_2_with_extension$stop_boundary[
  stop_idx
]


pdf(
  "figures/critical_freight_rate_extension_options_wrong.pdf",
  width = 8,
  height = 7
)


# Blank plotting area first
plot(
  NA,
  xlim = c(0, 8),
  ylim = c(0, 7000),
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = paste(
    "Critical freight rate curves for American-style T/C-POP",
    "with lockup period and extension options",
    sep = "\n"
  ),
  xaxt = "n",
  yaxt = "n"
)


# Subtle grid behind everything
grid(
  nx = 8,
  ny = 7,
  lty = 1,
  lwd = 0.5,
  col = "grey90"
)


# Axes
axis(
  side = 1,
  at = 0:8
)

axis(
  side = 2,
  at = seq(
    0,
    7000,
    by = 1000
  ),
  las = 1
)


# ------------------------------------------------------------
# Upper curve:
# Actual contract with extension options
# ------------------------------------------------------------

lines(
  case_2_with_extension$time_grid,
  case_2_with_extension$exercise_boundary,
  lwd = 2.2,
  col = "#8DB6D9"
)


# ------------------------------------------------------------
# Lower curve:
# Same contract without extension options
# ------------------------------------------------------------

lines(
  case_2_without_extension$time_grid,
  case_2_without_extension$exercise_boundary,
  lwd = 2.2,
  col = "#D8A7B1",
  lty = 2
)

# ------------------------------------------------------------
# Line at t = 3, where American exercise is allowed
# ------------------------------------------------------------

abline(
  v = 3,
  lty = 2,
  col = "grey60"
)

# ------------------------------------------------------------
# Stopping points at t = 5, 6, 7
# ------------------------------------------------------------

points(
  stop_times,
  stop_values,
  pch = 16,
  cex = 1.0
)


# Vertical dotted lines down from stopping points
segments(
  x0 = stop_times,
  y0 = 0,
  x1 = stop_times,
  y1 = stop_values,
  lty = 3,
  lwd = 1
)


# Labels for stopping points
text(
  x = stop_times,
  y = stop_values + 250,
  labels = paste0(
    "(",
    round(stop_times, 0),
    ", ",
    round(stop_values, 0),
    ")"
  ),
  cex = 0.75
)


# ------------------------------------------------------------
# Region labels
# ------------------------------------------------------------

text(
  x = 3.7,
  y = 6650,
  labels = "Exercise",
  cex = 0.8
)

text(
  x = 3.7,
  y = 5700,
  labels = "Continue",
  cex = 0.8
)

text(
  x = 3.7,
  y = 2200,
  labels = "Exercise",
  cex = 0.8
)

text(
  x = 3.7,
  y = 550,
  labels = "Continue",
  cex = 0.8
)


box()


dev.off()






# ============================================================
# Case 2 WITH extension options but kappa = 0.25
# ============================================================

model_par_kappa_025 <- model_par

model_par_kappa_025$kappa <- 0.25

case_2_with_extension_input_kappa_025 <- case_2_input
case_2_with_extension_input_kappa_025$extension_times <- c(3, 4, 5, 6, 7)

case_2_with_extension_kappa_025 <- finite_difference_tc_pop(
  
  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_with_extension_input_kappa_025,

  model_par = model_par_kappa_025,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)


# ============================================================
# Case 2 WITHOUT extension options but kappa = 0.25
# ============================================================

case_2_without_extension_input_kappa_025 <- case_2_input

case_2_without_extension_input_kappa_025$extension_times <- NULL

case_2_without_extension_kappa_025 <- finite_difference_tc_pop(

  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_without_extension_input_kappa_025,

  model_par = model_par_kappa_025,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)

beep(sound = 4)

# ============================================================
# Recreate Figure 9
# ============================================================

# Extension stopping points
stop_idx <- which(
  !is.na(case_2_with_extension_kappa_025$stop_boundary)
)

stop_times <- case_2_with_extension_kappa_025$time_grid[
  stop_idx
]

stop_values <- case_2_with_extension_kappa_025$stop_boundary[
  stop_idx
]






pdf(
  "figures/critical_freight_rate_extension_options_lower_boundary.pdf",
  width = 8,
  height = 7
)


# Blank plotting area first
plot(
  NA,
  xlim = c(0, 8),
  ylim = c(-12000, -5000),
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = paste(
    "Critical freight rate curves for American-style T/C-POP",
    "with lockup period and extension options",
    sep = "\n"
  ),
  xaxt = "n",
  yaxt = "n"
)


# Subtle grid behind everything
grid(
  nx = 8,
  ny = NULL,
  lty = 1,
  lwd = 0.5,
  col = "grey90"
)


# Axes
axis(
  side = 1,
  at = 0:8
)

axis(
  side = 2,
  at = seq(
    -12000,
    -5000,
    by = 1000
  ),
  las = 1
)


# ------------------------------------------------------------
# Upper curve:
# Actual contract with extension options
# ------------------------------------------------------------

lines(
  case_2_with_extension_kappa_025$time_grid,
  case_2_with_extension_kappa_025$exercise_boundary,
  lwd = 2.2,
  col = "#8DB6D9"
)


# ------------------------------------------------------------
# Lower curve:
# Same contract without extension options
# ------------------------------------------------------------

lines(
  case_2_without_extension_kappa_025$time_grid,
  case_2_without_extension_kappa_025$exercise_boundary,
  lwd = 2.2,
  col = "#D8A7B1",
  lty = 2
)


# ------------------------------------------------------------
# Line at t = 3, where American exercise is allowed
# ------------------------------------------------------------

abline(
  v = 3,
  lty = 2,
  col = "grey60"
)


# # ------------------------------------------------------------
# # Lower boundary of the freight-rate grid
# # ------------------------------------------------------------

# abline(
#   h = case_2_with_extension$x_min,
#   lty = 2,
#   lwd = 1.2,
#   col = "black"
# )


box()


dev.off()



# ============================================================
# Case 2 with higher strikes
# ============================================================

strike_times <- 3:8

strike_jpy <- c(
  2.70,
  2.57,
  2.44,
  2.31,
  2.18,
  2.05
) * 1e9

new_strike_jpy <- strike_jpy + 1.7e9

usd_jpy <- 110

new_strike_usd <- new_strike_jpy / usd_jpy


new_strike_func <- function(t) {

  K_3 <- new_strike_usd[1]

  K_8 <- new_strike_usd[6]

  K_3 +
    (K_8 - K_3) *
    ((t - 3) / (8 - 3))

}


# ============================================================
# Case 2 WITH extension options
# ============================================================

case_2_with_extension_input_strike <- case_2_input

case_2_with_extension_strike <- finite_difference_tc_pop(

  tc_rate_func = tc_rate_func,

  strike_func = new_strike_func,

  table_input = case_2_with_extension_input_strike,

  model_par = model_par,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)


# ============================================================
# Case 2 WITHOUT extension options
# ============================================================

case_2_without_extension_input_strike <- case_2_input

case_2_without_extension_input_strike$extension_times <- NULL

case_2_without_extension_strike <- finite_difference_tc_pop(

  tc_rate_func = tc_rate_func,

  strike_func = new_strike_func,

  table_input = case_2_without_extension_input_strike,

  model_par = model_par,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  tail_prob = 0.00001
)

beep(sound = 4)

# ============================================================
# Recreate Figure 9
# ============================================================

# Extension stopping points
stop_idx <- which(
  !is.na(case_2_with_extension_strike$stop_boundary)
)

stop_times <- case_2_with_extension_strike$time_grid[
  stop_idx
]

stop_values <- case_2_with_extension_strike$stop_boundary[
  stop_idx
]


pdf(
  "figures/critical_freight_rate_extension_options_strike.pdf",
  width = 8,
  height = 7
)


# Blank plotting area first
plot(
  NA,
  xlim = c(0, 8),
  ylim = c(0, 16000),
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = paste(
    "Critical freight rate curves for American-style T/C-POP",
    "with lockup period and extension options",
    sep = "\n"
  ),
  xaxt = "n",
  yaxt = "n"
)


# Subtle grid behind everything
grid(
  nx = 8,
  ny = 7,
  lty = 1,
  lwd = 0.5,
  col = "grey90"
)


# Axes
axis(
  side = 1,
  at = 0:8
)

axis(
  side = 2,
  at = seq(
    0,
    16000,
    by = 2000
  ),
  las = 1
)


# ------------------------------------------------------------
# Upper curve:
# Actual contract with extension options
# ------------------------------------------------------------

lines(
  case_2_with_extension_strike$time_grid,
  case_2_with_extension_strike$exercise_boundary,
  lwd = 2.2,
  col = "#8DB6D9"
)


# ------------------------------------------------------------
# Lower curve:
# Same contract without extension options
# ------------------------------------------------------------

lines(
  case_2_without_extension_strike$time_grid,
  case_2_without_extension_strike$exercise_boundary,
  lwd = 2.2,
  col = "#D8A7B1",
  lty = 2
)

# ------------------------------------------------------------
# Line at t = 3, where American exercise is allowed
# ------------------------------------------------------------

abline(
  v = 3,
  lty = 2,
  col = "grey60"
)

# ------------------------------------------------------------
# Stopping points at t = 5, 6, 7
# ------------------------------------------------------------

points(
  stop_times,
  stop_values,
  pch = 16,
  cex = 1.0
)


# Vertical dotted lines down from stopping points
segments(
  x0 = stop_times,
  y0 = 0,
  x1 = stop_times,
  y1 = stop_values,
  lty = 3,
  lwd = 1
)


# Labels for stopping points
text(
  x = stop_times,
  y = stop_values + 250,
  labels = paste0(
    "(",
    round(stop_times, 0),
    ", ",
    round(stop_values, 0),
    ")"
  ),
  cex = 0.75
)


# ------------------------------------------------------------
# Region labels
# ------------------------------------------------------------

text(
  x = 3.7,
  y = 15500,
  labels = "Exercise",
  cex = 0.8
)

text(
  x = 3.7,
  y = 14500,
  labels = "Continue",
  cex = 0.8
)

text(
  x = 4.3,
  y = 12500,
  labels = "Exercise",
  cex = 0.8
)

text(
  x = 4.3,
  y = 10300,
  labels = "Continue",
  cex = 0.8
)


box()


dev.off()
