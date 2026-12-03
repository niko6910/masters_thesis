# ============================================================
# Case 2 from Løchte & De Giovanni under arithmetic OU
# American T/C-POP with lock-up period and extension options
#
# Outputs:
#   1. figures/critical_freight_rate_extension_options.pdf
#   2. figures/critical_freight_rate_extension_options_strike.pdf
#   3. Boundary values at t = 3, 5, 6, 7, 8 printed to the
#      console (used in the text instead of labels in the plot)
#
# The kappa = 0.25 run has been removed (parked): kappa = 0.25
# is treated as a typo in Løchte & De Giovanni, see Section 10.1.
# ============================================================

source("finite_differences_functions_optimized.R")
source("case_2_plot_functions.R")

library(beepr)


# ============================================================
# Contract and model inputs
# ============================================================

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


# ============================================================
# Contracted daily T/C rates, USD/day
# ============================================================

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


# ============================================================
# Strike functions: original and higher (displaced) strikes
# ============================================================
#
# The strike prices fall by JPY 0.13 billion each year, so the
# piecewise-linear interpolation is one straight line from
# K(3) to K(8).
# ============================================================

strike_jpy <- c(
  2.70,
  2.57,
  2.44,
  2.31,
  2.18,
  2.05
) * 1e9

strike_displacement_jpy <- 1.7e9

usd_jpy <- 110

make_case_2_strike_func <- function(
  usd_jpy,
  displaced = FALSE
) {

  strike_jpy_use <- if (displaced) {
    strike_jpy + strike_displacement_jpy
  } else {
    strike_jpy
  }

  strike_usd <- strike_jpy_use / usd_jpy

  K_3 <- strike_usd[1]
  K_8 <- strike_usd[length(strike_usd)]

  function(t) {
    K_3 + (K_8 - K_3) * (t - 3) / (8 - 3)
  }

}

strike_func <- make_case_2_strike_func(usd_jpy, displaced = FALSE)

new_strike_func <- make_case_2_strike_func(usd_jpy, displaced = TRUE)

strike_func(3) / 1e6
strike_func(8) / 1e6
new_strike_func(3) / 1e6
new_strike_func(8) / 1e6


# ============================================================
# Helper: run one specification
# ============================================================

run_case_2 <- function(
  strike_func,
  with_extension = TRUE
) {

  input_case <- case_2_input

  if (!with_extension) {
    input_case$extension_times <- NULL
  }

  finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    strike_func = strike_func,
    table_input = input_case,
    model_par = model_par,
    option_type = "American",
    I = 2880L,
    J = 10000L,
    tail_prob = 0.00001
  )

}


# ============================================================
# Run the four specifications (USD/JPY = 110)
# ============================================================

case_2_with_extension <- run_case_2(
  strike_func,
  with_extension = TRUE
)

case_2_without_extension <- run_case_2(
  strike_func,
  with_extension = FALSE
)

case_2_with_extension_strike <- run_case_2(
  new_strike_func,
  with_extension = TRUE
)

case_2_without_extension_strike <- run_case_2(
  new_strike_func,
  with_extension = FALSE
)

beep(sound = 4)


# ============================================================
# Boundary values for the text
# ============================================================
#
# Expected (checked in Python port):
#   original: stopping 2,359 / 2,377 / 2,395 at t = 5, 6, 7;
#             purchase with extensions 6,436 at t = 3, 2,581 at t = 8
#   higher:   stopping 6,466 / 6,682 / 6,940;
#             purchase with extensions 15,059 at t = 3, 7,835 at t = 8
# ============================================================

cat("\nOriginal strike prices\n")

print_case_2_boundaries(
  case_2_with_extension,
  case_2_without_extension
)

cat("\nHigher strike prices\n")

print_case_2_boundaries(
  case_2_with_extension_strike,
  case_2_without_extension_strike
)



# ============================================================
# Figures: one pdf per plot, same style as the GMR figures
# ============================================================

dir.create(
  "figures",
  showWarnings = FALSE,
  recursive = TRUE
)


# ------------------------------------------------------------
# Original strike prices
# ------------------------------------------------------------

pdf(
  "figures/critical_freight_rate_extension_options.pdf",
  width = 7,
  height = 5
)

plot_case_2_boundaries(
  with_extension = case_2_with_extension,
  without_extension = case_2_without_extension,
  ylim = c(0, 7000),
  show_y_label = TRUE,
  show_legend = FALSE
)

dev.off()


# ------------------------------------------------------------
# Higher strike prices
# ------------------------------------------------------------

pdf(
  "figures/critical_freight_rate_extension_options_strike.pdf",
  width = 7,
  height = 5
)

plot_case_2_boundaries(
  with_extension = case_2_with_extension_strike,
  without_extension = case_2_without_extension_strike,
  ylim = c(0, 16000),
  show_y_label = FALSE,
  show_legend = TRUE,
  legend_position = "bottomleft"
)

dev.off()
