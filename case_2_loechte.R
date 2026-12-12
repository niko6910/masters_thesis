# ============================================================
# Run finite-difference examples from Løchte & De Giovanni
# ============================================================

# source("finite_differences_functions.R")
source("finite_differences_functions_optimized.R")

library(beepr)


# ============================================================
# Plotting function: critical freight-rate curves for Case 2
# ============================================================

source("case_2_plot_functions.R")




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

pdf(
  "figures/critical_freight_rate_extension_options.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_case_2_boundaries(
  with_extension = case_2_with_extension,
  without_extension = case_2_without_extension,
  ylim = c(0, 7000),
  title = "Original strike prices",
  show_y_label = TRUE,
  show_legend = TRUE
)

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

pdf(
  "figures/critical_freight_rate_extension_options_strike.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_case_2_boundaries(
  with_extension = case_2_with_extension_strike,
  without_extension = case_2_without_extension_strike,
  ylim = c(0, 16000),
  title = "Displaced strike prices",
  show_y_label = TRUE,
  show_legend = TRUE
)


dev.off()




# ============================================================
# Check: what do the extension options add?
#
# (a) Full contract minus 8-year contract without exits
#     = right to walk away (the parentheses in Table 8)
# (b) Full contract minus 5-year contract that ends at t = 5
#     = right to extend (Løchte's "intermediate freight rates")
# ============================================================

table_8_spot_rates <- c(
  2500, 5000, 7500, 10000,
  12500, 15000, 17500, 20000
)

value_at_spot <- function(result) {

  approx(
    x = result$X,
    y = result$value_matrix[1, ],
    xout = table_8_spot_rates
  )$y / 1e6

}


# ------------------------------------------------------------
# 5-year contract: lock-up until t = 3, American option from
# t = 3 to t = 5, and the charter simply ends at t = 5
# ------------------------------------------------------------

case_2_five_year_input <- case_2_input

case_2_five_year_input$maturity <- 5

case_2_five_year_input$extension_times <- NULL


case_2_five_year <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  strike_func = strike_func,
  table_input = case_2_five_year_input,
  model_par = model_par,
  option_type = "American",
  I = 1800L,          # Delta t = 5 / 1800 = 1/360, so t = 3 is on the grid
  J = 10000L,
  tail_prob = 0.00001
)

case_2_five_year_strike <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  strike_func = new_strike_func,
  table_input = case_2_five_year_input,
  model_par = model_par,
  option_type = "American",
  I = 1800L,
  J = 10000L,
  tail_prob = 0.00001
)

beep(sound = 4)


# ------------------------------------------------------------
# Compare (USD millions, USD/JPY = 110)
# ------------------------------------------------------------

extension_check <- data.frame(

  X0 = table_8_spot_rates,

  walk_away_original =
    value_at_spot(case_2_with_extension) -
    value_at_spot(case_2_without_extension),

  extend_original =
    value_at_spot(case_2_with_extension) -
    value_at_spot(case_2_five_year),

  walk_away_displaced =
    value_at_spot(case_2_with_extension_strike) -
    value_at_spot(case_2_without_extension_strike),

  extend_displaced =
    value_at_spot(case_2_with_extension_strike) -
    value_at_spot(case_2_five_year_strike)

)

print(round(extension_check, 3), row.names = FALSE)



# ============================================================
# Check: lower bound from buying the ship at t = 3
#
# V_ship(x, 0; 25) - N * (15,000 A(2,r) + 11,000 e^{-2r} A(1,r))
#   - e^{-3r} K(3)
# ============================================================

r <- model_par$r

pv_lockup_payments <- 360 * (
  15000 * A_func(2, r) +
    11000 * exp(-2 * r) * A_func(1, r)
)

buy_at_3 <- function(strike_function) {

  (
    ship_value_func(
      X = table_8_spot_rates,
      time = 0,
      scrap_time = 25,
      model_par = model_par
    ) -
      pv_lockup_payments -
      exp(-3 * r) * strike_function(3)
  ) / 1e6

}

pv_lockup_payments / 1e6     # expected: 13.773

bound_check <- data.frame(

  X0 = table_8_spot_rates,

  bound_original = buy_at_3(strike_func),
  without_ext_original = value_at_spot(case_2_without_extension),
  with_ext_original = value_at_spot(case_2_with_extension),

  bound_displaced = buy_at_3(new_strike_func),
  without_ext_displaced = value_at_spot(case_2_without_extension_strike),
  with_ext_displaced = value_at_spot(case_2_with_extension_strike)

)

print(round(bound_check, 3), row.names = FALSE)

# Every value should be >= its bound (up to rounding).
min(
  bound_check$without_ext_original - bound_check$bound_original,
  bound_check$with_ext_original - bound_check$bound_original,
  bound_check$without_ext_displaced - bound_check$bound_displaced,
  bound_check$with_ext_displaced - bound_check$bound_displaced
)





# ============================================================
# Check: gap between purchase and stopping boundaries
# at the extension dates t = 5, 6, 7
# ============================================================

extension_dates <- c(
  5,
  6,
  7
)

boundaries_at_dates <- function(result) {

  idx <- sapply(
    extension_dates,
    function(t) which.min(abs(result$time_grid - t))
  )

  data.frame(
    t = extension_dates,
    purchase = result$exercise_boundary[idx],
    stopping = result$stop_boundary[idx],
    gap = result$exercise_boundary[idx] - result$stop_boundary[idx]
  )

}

# Original strike prices
print(
  round(boundaries_at_dates(case_2_with_extension)),
  row.names = FALSE
)

# Displaced strike prices
print(
  round(boundaries_at_dates(case_2_with_extension_strike)),
  row.names = FALSE
)



# ============================================================
# Boundaries at given dates (same helper as in the GMR script)
# ============================================================

boundary_at <- function(result, t) {
  i <- which.min(abs(result$time_grid - t))
  c(exercise = result$exercise_boundary[i],
    stop = result$stop_boundary[i])
}

# Original strikes (check: 6,436 / 917 at t = 3, stop 2,359 at t = 5)
boundary_at(case_2_with_extension, 3)
boundary_at(case_2_without_extension, 3)
boundary_at(case_2_with_extension, 5)


# ============================================================
# Displaced strikes, WITH extension options
# ============================================================

new_strike_usd <- (strike_jpy + 1.7e9) / usd_jpy

new_strike_func <- function(t) {
  new_strike_usd[1] + (new_strike_usd[6] - new_strike_usd[1]) * ((t - 3) / (8 - 3))
}

case_2_with_extension_strike <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  strike_func = new_strike_func,
  table_input = case_2_with_extension_input,
  model_par = model_par,
  option_type = "American",
  I = 2880L,
  J = 10000L,
  tail_prob = 0.00001
)

# The number for Table D.1 (currently 15,000) and a check of the
# stopping boundary (should be 6,466 at t = 5)
boundary_at(case_2_with_extension_strike, 3)
boundary_at(case_2_with_extension_strike, 5)