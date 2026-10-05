# ============================================================
# Run Løchte & De Giovanni Case 2 step by step
# ============================================================

source("finite_differences_case2_stepwise.R")

library(beepr)

model_par <- list(
  r = 0.05,
  theta_star = 9000,
  kappa = 0.25,
  scrap_value = 1e6,
  sigma = 3000,
  alpha = 0.5
)

case_2_input <- list(
  spot_rate_0 = 5000,
  time = 0,
  maturity = 8,
  remaining_ship_life = 25,
  lockup_end = 3,
  stop_times = c(5, 6, 7)
)

case_2_tc_rate_func <- function(t) {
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

usd_jpy <- 110

strike_times <- 3:8
strike_jpy_billion <- c(
  2.70,
  2.57,
  2.44,
  2.31,
  2.18,
  2.05
)

strike_usd <- strike_jpy_billion * 1e9 / usd_jpy

case_2_strike_func <- approxfun(
  x = strike_times,
  y = strike_usd,
  method = "linear",
  rule = 2
)

# ------------------------------------------------------------
# Actual contract: exit/extension rights at t = 5, 6, 7
# ------------------------------------------------------------

case_2_result_extension <- finite_difference_case2_stepwise(
  tc_rate_func = case_2_tc_rate_func,
  strike_func = case_2_strike_func,
  table_input = case_2_input,
  model_par = model_par,
  include_extension = TRUE,
  I = 2880L,
  J = 10000L,
  # Start with the economically relevant non-negative domain.
  # Later, test sensitivity to this boundary choice.
  X_min_override = 0,
  X_max_override = 25000
)

beep(sound = 4)

# ------------------------------------------------------------
# Comparison contract: no exit/extension rights
# ------------------------------------------------------------

case_2_result_no_extension <- finite_difference_case2_stepwise(
  tc_rate_func = case_2_tc_rate_func,
  strike_func = case_2_strike_func,
  table_input = case_2_input,
  model_par = model_par,
  include_extension = FALSE,
  I = 2880L,
  J = 10000L,
  X_min_override = 0,
  X_max_override = 25000
)

beep(sound = 8)

# ------------------------------------------------------------
# Diagnostics at the three extension dates
# ------------------------------------------------------------

idx5 <- case_2_result_extension$special_indices["t5"]
idx6 <- case_2_result_extension$special_indices["t6"]
idx7 <- case_2_result_extension$special_indices["t7"]

stopping_points <- data.frame(
  time = c(5, 6, 7),
  critical_freight_rate = case_2_result_extension$stop_boundary[
    c(idx5, idx6, idx7)
  ]
)

print(stopping_points)

cat("\nPurchase-boundary range with extension:\n")
print(
  range(
    case_2_result_extension$exercise_boundary,
    na.rm = TRUE
  )
)

cat("\nPurchase-boundary range without extension:\n")
print(
  range(
    case_2_result_no_extension$exercise_boundary,
    na.rm = TRUE
  )
)

# Inspect the three decisions directly at an extension date.
# Example: t = 5 around freight rates 0-7000.
check_t5 <- data.frame(
  X = case_2_result_extension$X,
  continuation = case_2_result_extension$continuation_matrix[idx5, ],
  exercise = case_2_result_extension$exercise_matrix[idx5, ],
  decision = case_2_result_extension$decision_matrix[idx5, ],
  value = case_2_result_extension$value_matrix[idx5, ]
)

print(
  head(
    check_t5[
      check_t5$X <= 7000,
    ],
    20
  )
)

# ------------------------------------------------------------
# Figure 9-style plot
# ------------------------------------------------------------

plot_case2_stepwise <- function(
  result_extension,
  result_no_extension,
  ylim = c(0, 7000)
) {

  t <- result_extension$time_grid

  boundary_extension <- result_extension$exercise_boundary
  boundary_no_extension <- result_no_extension$exercise_boundary

  boundary_extension[t < 3] <- NA_real_
  boundary_no_extension[t < 3] <- NA_real_

  par(
    mar = c(4.2, 5.6, 3.5, 1.5),
    mgp = c(2.4, 0.7, 0)
  )

  plot(
    NA,
    xlim = c(0, 8),
    ylim = ylim,
    xlab = "",
    ylab = "",
    main = paste(
      "Critical Freight Rate Curves for American-style T/C-POP",
      "with Lock-up Period and Extension Options",
      sep = "\n"
    ),
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )

  axis(
    side = 1,
    at = 0:8
  )

  y_ticks <- seq(
    ylim[1],
    ylim[2],
    by = 1000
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

  abline(
    h = y_ticks[
      y_ticks > ylim[1] &
        y_ticks < ylim[2]
    ],
    col = "grey92"
  )

  lines(
    t,
    boundary_extension,
    lwd = 2.8,
    lty = 1,
    col = "#8DA0CB"
  )

  lines(
    t,
    boundary_no_extension,
    lwd = 2.8,
    lty = 2,
    col = "#FC8D62"
  )

  stop_rows <- which(
    !is.na(result_extension$stop_boundary)
  )

  points(
    t[stop_rows],
    result_extension$stop_boundary[stop_rows],
    pch = 16,
    cex = 1.1,
    col = "#66C2A5"
  )

  for (row in stop_rows) {
    text(
      x = t[row],
      y = result_extension$stop_boundary[row],
      labels = paste0(
        "(",
        round(t[row]),
        ", ",
        round(result_extension$stop_boundary[row]),
        ")"
      ),
      pos = 3,
      cex = 0.85
    )
  }

  mtext(
    "Time (years)",
    side = 1,
    line = 2.5
  )

  mtext(
    "Critical freight rate (USD/day)",
    side = 2,
    line = 4.2
  )

  legend(
    "topleft",
    legend = c(
      "With extension/exit options",
      "Without extension/exit options",
      "Stopping points"
    ),
    col = c(
      "#8DA0CB",
      "#FC8D62",
      "#66C2A5"
    ),
    lty = c(1, 2, NA),
    lwd = c(2.8, 2.8, NA),
    pch = c(NA, NA, 16),
    bty = "n"
  )
}

plot_case2_stepwise(
  case_2_result_extension,
  case_2_result_no_extension
)
