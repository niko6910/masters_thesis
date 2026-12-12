# ============================================================
# Case 2 under the OU model (Section 6.2)
# American T/C-POP with lock-up period and extension options
#
# Produces:
#   Figure 6.2      Critical freight rates and stopping boundaries
#   Table 6.5       Contract values for USD/JPY = 100, 110, 120
#   Section 6.2.4   Right to walk away, right to extend and the
#                   lower bound (6.6) from buying at t = 3
#   Table E.1       OU column (boundaries at t = 3 and t = 5)
# ============================================================

source("ou_finite_differences.R")
source("case_2_plot_functions.R")

library(beepr)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)


# ============================================================
# Model parameters
# ============================================================

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate (USD/day)
  theta_star = 9000,

  # Speed of mean reversion
  kappa = 0.05,

  # Scrap value of the ship
  scrap_value = 1e6,

  # Freight-rate volatility (USD/day)
  sigma = 3000,

  # Crank-Nicolson weight
  alpha = 0.5

)


# ============================================================
# Contract
# ============================================================

# spot_rate_0 = theta* is only used to construct the grid.
# Values at other initial freight rates are read from the same
# solution at t = 0.
case_2_input <- list(

  spot_rate_0 = 9000,

  time = 0,

  maturity = 8,

  remaining_ship_life = 25,

  # End of the lock-up period
  exercise_start_time = 3,

  # Dates at which the charter can be extended or allowed to expire
  extension_times = c(5, 6, 7)

)

# Initial ship value (Section 6.2.1)
ship_value_func(
  X = 7500,
  time = case_2_input$time,
  scrap_time = case_2_input$remaining_ship_life,
  model_par = model_par
) / 1e6


# ------------------------------------------------------------
# Contracted T/C rates (Table 6.4)
# ------------------------------------------------------------

tc_rate_func <- function(t) {

  if (t < 2) {
    15000
  } else if (t < 3) {
    11000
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


# ------------------------------------------------------------
# Strike prices (Table 6.4)
# ------------------------------------------------------------
# Strikes are given in JPY at t = 3, 4, ..., 8 and fall by the
# same amount every year, so the strike function is linear.
# The displaced strikes add JPY 1.7 billion to every strike.

strike_jpy <- c(2.70, 2.57, 2.44, 2.31, 2.18, 2.05) * 1e9

make_case_2_strike_func <- function(usd_jpy, displaced = FALSE) {

  strike_usd <- (strike_jpy + if (displaced) 1.7e9 else 0) / usd_jpy

  K_3 <- strike_usd[1]
  K_8 <- strike_usd[6]

  function(t) K_3 + (K_8 - K_3) * ((t - 3) / (8 - 3))
}

# Main specification: USD/JPY = 110
strike_func     <- make_case_2_strike_func(110, displaced = FALSE)
new_strike_func <- make_case_2_strike_func(110, displaced = TRUE)

strike_func(3) / 1e6
strike_func(8) / 1e6


# ============================================================
# Finite-difference runs (USD/JPY = 110)
# ============================================================

run_case_2_full <- function(strike_function, with_extension) {

  input <- case_2_input

  if (!with_extension) {
    input$extension_times <- NULL
  }

  finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    strike_func = strike_function,
    table_input = input,
    model_par = model_par,
    option_type = "American",
    I = 2880L,
    J = 10000L,
    tail_prob = 0.00001
  )

}

# Original strike prices
case_2_with_extension    <- run_case_2_full(strike_func, with_extension = TRUE)
case_2_without_extension <- run_case_2_full(strike_func, with_extension = FALSE)

# Displaced strike prices
case_2_with_extension_strike    <- run_case_2_full(new_strike_func, with_extension = TRUE)
case_2_without_extension_strike <- run_case_2_full(new_strike_func, with_extension = FALSE)

beep(sound = 4)


# ============================================================
# Figure 6.2: critical freight rates
# ============================================================

# Original strike prices (top panel)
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


# Displaced strike prices (bottom panel)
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
# Purchase and stopping boundaries (Section 6.2.3, Table E.1)
# ============================================================

boundary_at <- function(result, t) {

  i <- which.min(abs(result$time_grid - t))

  c(
    exercise = result$exercise_boundary[i],
    stop = result$stop_boundary[i]
  )

}

check_times <- c(3, 5, 6, 7)

boundary_check <- data.frame(

  time = check_times,

  purchase_with_original = sapply(check_times, function(t)
    boundary_at(case_2_with_extension, t)["exercise"]),

  purchase_without_original = sapply(check_times, function(t)
    boundary_at(case_2_without_extension, t)["exercise"]),

  stop_original = sapply(check_times, function(t)
    boundary_at(case_2_with_extension, t)["stop"]),

  purchase_with_displaced = sapply(check_times, function(t)
    boundary_at(case_2_with_extension_strike, t)["exercise"]),

  stop_displaced = sapply(check_times, function(t)
    boundary_at(case_2_with_extension_strike, t)["stop"])

)

print(round(boundary_check), row.names = FALSE)

# Expected (Table E.1, OU column):
#   original:  purchase at t = 3: 6,436 with / 917 without,
#              stopping at t = 5: 2,359
#   displaced: purchase at t = 3: 15,059, stopping at t = 5: 6,466


# ============================================================
# Values at selected initial freight rates
# ============================================================

case_2_spot_rates <- c(
  2500, 5000, 7500, 10000,
  12500, 15000, 17500, 20000
)

value_at_spot <- function(result) {

  approx(
    x = result$X,
    y = result$value_matrix[1, ],
    xout = case_2_spot_rates
  )$y / 1e6

}


# ============================================================
# What do the extension options add? (Section 6.2.4)
#
# (a) Full contract minus 8-year contract without exits
#     = right to walk away (values in parentheses in Table 6.5)
# (b) Full contract minus a contract that ends at t = 5
#     = right to extend
# ============================================================

# Contract that ends at t = 5: lock-up until t = 3, American
# purchase option from t = 3 to t = 5, no extensions
case_2_five_year_input <- case_2_input

case_2_five_year_input$maturity <- 5

case_2_five_year_input$extension_times <- NULL

run_case_2_five_year <- function(strike_function) {

  finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    strike_func = strike_function,
    table_input = case_2_five_year_input,
    model_par = model_par,
    option_type = "American",
    I = 1800L,          # Delta t = 5 / 1800 = 1/360, so t = 3 is on the grid
    J = 10000L,
    tail_prob = 0.00001
  )

}

case_2_five_year        <- run_case_2_five_year(strike_func)
case_2_five_year_strike <- run_case_2_five_year(new_strike_func)

beep(sound = 4)

extension_check <- data.frame(

  X0 = case_2_spot_rates,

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
# Lower bound from buying the ship at t = 3, eq. (6.6)
#
# V_ship(x, 0; 25) - N * (15,000 A(2,r) + 11,000 e^{-2r} A(1,r))
#   - e^{-3r} K(3)
# ============================================================

r <- model_par$r

pv_lockup_payments <- 360 * (
  15000 * A_func(2, r) +
    11000 * exp(-2 * r) * A_func(1, r)
)

pv_lockup_payments / 1e6     # expected: 13.773

buy_at_3 <- function(strike_function) {

  (
    ship_value_func(
      X = case_2_spot_rates,
      time = 0,
      scrap_time = 25,
      model_par = model_par
    ) -
      pv_lockup_payments -
      exp(-3 * r) * strike_function(3)
  ) / 1e6

}

bound_check <- data.frame(

  X0 = case_2_spot_rates,

  bound_original = buy_at_3(strike_func),
  without_ext_original = value_at_spot(case_2_without_extension),
  with_ext_original = value_at_spot(case_2_with_extension),

  bound_displaced = buy_at_3(new_strike_func),
  without_ext_displaced = value_at_spot(case_2_without_extension_strike),
  with_ext_displaced = value_at_spot(case_2_with_extension_strike)

)

print(round(bound_check, 3), row.names = FALSE)

# Every value should be >= its bound (up to rounding)
min(
  bound_check$without_ext_original - bound_check$bound_original,
  bound_check$with_ext_original - bound_check$bound_original,
  bound_check$without_ext_displaced - bound_check$bound_displaced,
  bound_check$with_ext_displaced - bound_check$bound_displaced
)


# ============================================================
# Table 6.5: contract values for USD/JPY = 100, 110 and 120
# ============================================================
# The four runs for USD/JPY = 110 above are reused, so only
# 100 and 120 need new runs (four each).

# One run, returning only the time-0 values at case_2_spot_rates
run_case_2_values <- function(strike_function, with_extension) {

  result <- run_case_2_full(strike_function, with_extension)

  if (min(case_2_spot_rates) < min(result$X) ||
      max(case_2_spot_rates) > max(result$X)) {
    stop("The grid does not cover all freight rates in Table 6.5.")
  }

  values <- value_at_spot(result)

  rm(result)
  gc(verbose = FALSE)

  values
}

exchange_rates <- c(100, 110, 120)

empty_table <- matrix(
  NA_real_,
  nrow = length(case_2_spot_rates),
  ncol = length(exchange_rates),
  dimnames = list(case_2_spot_rates, exchange_rates)
)

table_6_5 <- list(
  original_with     = empty_table,
  original_without  = empty_table,
  displaced_with    = empty_table,
  displaced_without = empty_table
)

# USD/JPY = 110: reuse the runs above
table_6_5$original_with[, "110"]     <- value_at_spot(case_2_with_extension)
table_6_5$original_without[, "110"]  <- value_at_spot(case_2_without_extension)
table_6_5$displaced_with[, "110"]    <- value_at_spot(case_2_with_extension_strike)
table_6_5$displaced_without[, "110"] <- value_at_spot(case_2_without_extension_strike)

# USD/JPY = 100 and 120: new runs
for (fx in c(100, 120)) {

  col <- as.character(fx)

  original  <- make_case_2_strike_func(fx, displaced = FALSE)
  displaced <- make_case_2_strike_func(fx, displaced = TRUE)

  table_6_5$original_with[, col]     <- run_case_2_values(original,  with_extension = TRUE)
  table_6_5$original_without[, col]  <- run_case_2_values(original,  with_extension = FALSE)
  table_6_5$displaced_with[, col]    <- run_case_2_values(displaced, with_extension = TRUE)
  table_6_5$displaced_without[, col] <- run_case_2_values(displaced, with_extension = FALSE)
}

beep(sound = 4)

# Values in parentheses in Table 6.5 are those without extension options
for (nm in names(table_6_5)) {
  cat("\nTable 6.5:", nm, "(USD million)\n")
  print(round(table_6_5[[nm]], 3))
}
