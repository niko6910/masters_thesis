# ============================================================
# Case 2 under GMR (Section 7.6 and Appendix E)
# Figure 7.4, Table 7.6 and Table E.1. Same structure as
# ou_case_2.R.
# ============================================================

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

source("gmr_functions.R")
source("gmr_finite_differences.R")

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


# ============================================================
# Model parameters: GMR matched to the OU long-run moments
# (OU: theta* = 9,000, kappa = 0.05, sigma = 3,000)
# ============================================================

matched <- match_geometric_parameters(

  kappa = 0.05,

  theta_star = 9000,

  sigma = 3000

)

model_par_g <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Speed of mean reversion (same as under OU)
  kappa_hat = matched$kappa_hat,

  # Long-run level of the logarithmic freight rate
  theta_hat_star = matched$theta_hat_star,

  # Volatility of the logarithmic freight rate
  sigma_hat = matched$sigma_hat,

  # Scrap value of the ship
  scrap_value = 1e6,

  # Crank-Nicolson weight
  alpha = 0.5

)

model_par_g$sigma_hat    
model_par_g$theta_hat_star  

ship_value_g_func(X = case_2_input$spot_rate_0,
                  time = case_2_input$time,
                  scrap_time = case_2_input$remaining_ship_life,
                  model_par = model_par_g)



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




# ============================================================
# Case 2 WITH extension options
# ============================================================

case_2_with_extension_input <- case_2_input

case_2_with_extension <- finite_difference_tc_pop_g(

  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_with_extension_input,

  model_par = model_par_g,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  I_ship = 1200L,

  tail_prob = 0.00001
)


# ============================================================
# Case 2 WITHOUT extension options
# ============================================================

case_2_without_extension_input <- case_2_input

case_2_without_extension_input$extension_times <- NULL

case_2_without_extension <- finite_difference_tc_pop_g(

  tc_rate_func = tc_rate_func,

  strike_func = strike_func,

  table_input = case_2_without_extension_input,

  model_par = model_par_g,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  I_ship = 1200L,

  tail_prob = 0.00001
)

beep(sound = 4)

case_2_with_extension$x_min
case_2_with_extension$x_max


# ============================================================
# Recreate Figure 9 under GMR
# (same y-axis as the OU figure, so the two can be compared)
# ============================================================

pdf(
  "figures/case_2_geometric_original.pdf",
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
# Case 2 with higher strikes
# ============================================================

new_strike_jpy <- strike_jpy + 1.7e9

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

case_2_with_extension_strike <- finite_difference_tc_pop_g(

  tc_rate_func = tc_rate_func,

  strike_func = new_strike_func,

  table_input = case_2_with_extension_input_strike,

  model_par = model_par_g,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  I_ship = 1200L,

  tail_prob = 0.00001
)


# ============================================================
# Case 2 WITHOUT extension options
# ============================================================

case_2_without_extension_input_strike <- case_2_input

case_2_without_extension_input_strike$extension_times <- NULL

case_2_without_extension_strike <- finite_difference_tc_pop_g(

  tc_rate_func = tc_rate_func,

  strike_func = new_strike_func,

  table_input = case_2_without_extension_input_strike,

  model_par = model_par_g,

  option_type = "American",

  I = 2880L,

  J = 10000L,

  I_ship = 1200L,

  tail_prob = 0.00001
)

beep(sound = 4)

# ============================================================
# Recreate Figure 9 under GMR (higher strikes)
# ============================================================

pdf(
  "figures/case_2_geometric_higher_strikes.pdf",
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
# Numbers for the text: critical freight rates and stopping
# boundaries (compare with the OU numbers in Section 10.3)
# ============================================================

boundary_at <- function(result, t) {

  i <- which.min(
    abs(result$time_grid - t)
  )

  c(
    exercise = result$exercise_boundary[i],
    stop = result$stop_boundary[i]
  )

}

boundary_check <- data.frame(

  time = c(3, 5, 6, 7, 8),

  purchase_with_original = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_with_extension, t)["exercise"]),

  purchase_without_original = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_without_extension, t)["exercise"]),

  stop_original = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_with_extension, t)["stop"]),

  purchase_with_displaced = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_with_extension_strike, t)["exercise"]),

  purchase_without_displaced = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_without_extension_strike, t)["exercise"]),

  stop_displaced = sapply(c(3, 5, 6, 7, 8), function(t)
    boundary_at(case_2_with_extension_strike, t)["stop"])

)

print(round(boundary_check), row.names = FALSE)

# OU values for comparison (Section 10.3):
#   t = 3 purchase: 6,436 with / 917 without (original strikes)
#   stopping at t = 5, 6, 7: 2,359 / 2,377 / 2,395 (original strikes)
#   t = 3 purchase: about 15,000 with / 12,500 without (displaced)
#   stopping at t = 5, 6, 7: 6,466 / 6,682 / 6,940 (displaced)




# ============================================================
# Table 8 under GMR (USD/JPY = 110)
# ============================================================

table_8_spot_rates <- c(
  2500, 5000, 7500, 10000,
  12500, 15000, 17500, 20000
)

# The GMR grid is equally spaced in y = log(x), so we
# interpolate in y
value_at_spot <- function(result) {

  approx(
    x = result$Y,
    y = result$value_matrix[1, ],
    xout = log(table_8_spot_rates)
  )$y / 1e6

}

table_8_g <- data.frame(

  X0 = table_8_spot_rates,

  with_ext_original = value_at_spot(case_2_with_extension),
  without_ext_original = value_at_spot(case_2_without_extension),

  with_ext_displaced = value_at_spot(case_2_with_extension_strike),
  without_ext_displaced = value_at_spot(case_2_without_extension_strike)

)

print(round(table_8_g, 3), row.names = FALSE)

# Expected (old GMR run, may differ in the third decimal):
#   with_ext_original:     -11.201 -0.226  9.572 18.452 26.704 34.498 41.939 49.096
#   without_ext_original:  -11.971 -0.293  9.564 18.451 26.704 34.498 41.939 49.096
#   with_ext_displaced:    -14.546 -8.339 -1.054  6.575 14.188 21.644 28.899 35.952
#   without_ext_displaced: -21.363 -12.279 -3.252  5.343 13.485 21.234 28.656 35.804




# ============================================================
# Check: what do the extension options add?
#
# (a) Full contract minus 8-year contract without exits
#     = right to walk away (the parentheses in Table 8)
# (b) Full contract minus 5-year contract that ends at t = 5
#     = right to extend (Løchte's "intermediate freight rates")
# ============================================================

# ------------------------------------------------------------
# 5-year contract: lock-up until t = 3, American option from
# t = 3 to t = 5, and the charter simply ends at t = 5
# ------------------------------------------------------------

case_2_five_year_input <- case_2_input

case_2_five_year_input$maturity <- 5

case_2_five_year_input$extension_times <- NULL


case_2_five_year <- finite_difference_tc_pop_g(
  tc_rate_func = tc_rate_func,
  strike_func = strike_func,
  table_input = case_2_five_year_input,
  model_par = model_par_g,
  option_type = "American",
  I = 1800L,          # Delta t = 5 / 1800 = 1/360, so t = 3 is on the grid
  J = 10000L,
  I_ship = 1200L,
  tail_prob = 0.00001
)

case_2_five_year_strike <- finite_difference_tc_pop_g(
  tc_rate_func = tc_rate_func,
  strike_func = new_strike_func,
  table_input = case_2_five_year_input,
  model_par = model_par_g,
  option_type = "American",
  I = 1800L,
  J = 10000L,
  I_ship = 1200L,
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

# OU values for comparison (Section 10.4):
#   walk_away_original at 2,500: 2.751, at 20,000: 0.004
#   walk_away_displaced at 2,500: 5.827, at 20,000: 0.147




# ============================================================
# Check: lower bound from buying the ship at t = 3
#
# V_ship(x, 0; 25) - N * (15,000 A(2,r) + 11,000 e^{-2r} A(1,r))
#   - e^{-3r} K(3)
#
# Same as in case_2_loechte_v3.R, but with the GMR ship value
# ============================================================

r <- model_par_g$r

pv_lockup_payments <- 360 * (
  15000 * A_func(2, r) +
    11000 * exp(-2 * r) * A_func(1, r)
)

buy_at_3 <- function(strike_function) {

  (
    ship_value_g_func(
      X = table_8_spot_rates,
      time = 0,
      scrap_time = 25,
      model_par = model_par_g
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

# Expected bound_original:  -11.971 -0.293  9.564 18.451 26.704 34.498 41.939 49.097
# Expected bound_displaced: -25.273 -13.595 -3.738  5.149 13.402 21.197 28.638 35.795




#### Test of the GMR distribution against the OU distribution (for the same mean and variance)

# OU
pnorm(1000, mean = exp(-0.1) * 3000 + (1 - exp(-0.1)) * 9000,
      sd = 3000 * sqrt((1 - exp(-0.2)) / 0.1))            # about 0.26
# GMR
pnorm(log(1000), mean = exp(-0.1) * log(3000) + (1 - exp(-0.1)) * 8.731373,
      sd = sqrt(0.2733522^2 / 0.1 * (1 - exp(-0.2))))     # about 0.001





# ============================================================
# Robustness check: local volatility matching
#
# sigma_hat = sigma / theta*  (the GMR volatility equals the OU
# volatility at the long-run mean), with theta_hat_star chosen
# so that the long-run MEAN is still matched (7.9):
#   theta_hat_star = log(theta*) - sigma_hat^2 / (4 kappa)
# The long-run variance is then no longer matched.
# ============================================================

model_par_loc <- model_par_g

model_par_loc$sigma_hat <- 3000 / 9000

model_par_loc$theta_hat_star <-
  log(9000) - model_par_loc$sigma_hat^2 / (4 * model_par_loc$kappa_hat)

model_par_loc$sigma_hat         # expected: 0.3333
model_par_loc$theta_hat_star    # expected: 8.5494


# Same settings as the main runs above
run_case_2_loc <- function(strike_function, extension) {

  input <- case_2_input

  if (!extension) {
    input$extension_times <- NULL
  }

  finite_difference_tc_pop_g(
    tc_rate_func = tc_rate_func,
    strike_func = strike_function,
    table_input = input,
    model_par = model_par_loc,
    option_type = "American",
    I = 2880L,
    J = 10000L,
    I_ship = 1200L,
    tail_prob = 0.00001
  )

}

loc_with_original     <- run_case_2_loc(strike_func, extension = TRUE)
loc_without_original  <- run_case_2_loc(strike_func, extension = FALSE)
loc_with_displaced    <- run_case_2_loc(new_strike_func, extension = TRUE)
loc_without_displaced <- run_case_2_loc(new_strike_func, extension = FALSE)

beep(sound = 4)

# Grid range (wider than before because of the larger variance)
loc_with_original$x_min
loc_with_original$x_max


# ------------------------------------------------------------
# (1) Critical freight rates and stopping boundaries
#     long-run matched (lr) vs local volatility matched (loc)
# ------------------------------------------------------------

check_times <- c(3, 5, 6, 7)

boundary_compare <- data.frame(

  time = check_times,

  purchase_with_orig_lr  = sapply(check_times, function(t) boundary_at(case_2_with_extension, t)["exercise"]),
  purchase_with_orig_loc = sapply(check_times, function(t) boundary_at(loc_with_original, t)["exercise"]),

  purchase_without_orig_lr  = sapply(check_times, function(t) boundary_at(case_2_without_extension, t)["exercise"]),
  purchase_without_orig_loc = sapply(check_times, function(t) boundary_at(loc_without_original, t)["exercise"]),

  stop_orig_lr  = sapply(check_times, function(t) boundary_at(case_2_with_extension, t)["stop"]),
  stop_orig_loc = sapply(check_times, function(t) boundary_at(loc_with_original, t)["stop"]),

  purchase_with_disp_lr  = sapply(check_times, function(t) boundary_at(case_2_with_extension_strike, t)["exercise"]),
  purchase_with_disp_loc = sapply(check_times, function(t) boundary_at(loc_with_displaced, t)["exercise"]),

  stop_disp_lr  = sapply(check_times, function(t) boundary_at(case_2_with_extension_strike, t)["stop"]),
  stop_disp_loc = sapply(check_times, function(t) boundary_at(loc_with_displaced, t)["stop"])

)

print(round(boundary_compare), row.names = FALSE)

# OU for comparison: t = 3 purchase 6,436 with / 917 without (original),
# stopping 2,359 / 2,377 / 2,395 (original), 6,466 / 6,682 / 6,940 (displaced)


# ------------------------------------------------------------
# (2) Contract values (Table 7.7 layout) under local matching
# ------------------------------------------------------------

table_8_loc <- data.frame(

  X0 = table_8_spot_rates,

  with_ext_original     = value_at_spot(loc_with_original),
  without_ext_original  = value_at_spot(loc_without_original),

  with_ext_displaced    = value_at_spot(loc_with_displaced),
  without_ext_displaced = value_at_spot(loc_without_displaced)

)

print(round(table_8_loc, 3), row.names = FALSE)


# ------------------------------------------------------------
# (3) Value of the right to walk away: OU vs GMR lr vs GMR loc
# ------------------------------------------------------------

walk_away_compare <- data.frame(

  X0 = table_8_spot_rates,

  orig_lr  = value_at_spot(case_2_with_extension) - value_at_spot(case_2_without_extension),
  orig_loc = value_at_spot(loc_with_original)     - value_at_spot(loc_without_original),

  disp_lr  = value_at_spot(case_2_with_extension_strike) - value_at_spot(case_2_without_extension_strike),
  disp_loc = value_at_spot(loc_with_displaced)           - value_at_spot(loc_without_displaced)

)

print(round(walk_away_compare, 3), row.names = FALSE)

# OU for comparison: original 2.751 (2,500), 1.573 (5,000), 0.004 (20,000);
#                    displaced 5.827 (2,500), 2.006 (10,000), 0.147 (20,000)


# ------------------------------------------------------------
# (4) Lower bound from buying at t = 3, with the local-matched
#     ship value (every value should be >= its bound)
# ------------------------------------------------------------

buy_at_3_loc <- function(strike_function) {

  (
    ship_value_g_func(
      X = table_8_spot_rates,
      time = 0,
      scrap_time = 25,
      model_par = model_par_loc
    ) -
      pv_lockup_payments -
      exp(-3 * r) * strike_function(3)
  ) / 1e6

}

min(
  table_8_loc$without_ext_original  - buy_at_3_loc(strike_func),
  table_8_loc$with_ext_original     - buy_at_3_loc(strike_func),
  table_8_loc$without_ext_displaced - buy_at_3_loc(new_strike_func),
  table_8_loc$with_ext_displaced    - buy_at_3_loc(new_strike_func)
)


# ------------------------------------------------------------
# (5) Volatility at a freight rate of 3,000 under each matching
# ------------------------------------------------------------

c(OU = 3000,
  GMR_lr  = model_par_g$sigma_hat   * 3000,    # about 820
  GMR_loc = model_par_loc$sigma_hat * 3000)    # 1,000