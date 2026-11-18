# ============================================================
# Case 1 from Løchte & De Giovanni
# Bermudan T/C-POP under geometric mean reversion
# ============================================================

source("geometric_functions.R")
source("finite_differences_functions_geometric.R")


# ============================================================
# Model parameters
# ============================================================

matched <- match_geometric_parameters(
  kappa = 0.25,
  theta_star = 20000,
  sigma = 5000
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

I <- 1800L
J <- 10000L
I_ship <- 1200L

X_min <- 1
X_max <- 100000


# ============================================================
# Contracted T/C rates
# ============================================================

tc_rate_func <- function(t) {

  if (t < 5) {

    return(27450)

  } else if (t < 10) {

    return(22600)

  } else {

    return(19750)

  }
}


# ============================================================
# Case 1: Original strike prices
# ============================================================

case_1_input <- list(
  spot_rate_0 = 20000,
  time = 0,
  maturity = 15,
  remaining_ship_life = 25,
  exercise_times = c(5, 10, 15),
  exercise_strikes = c(61e6, 44e6, 24e6)
)

case_1_result <- finite_difference_tc_pop_g(
  tc_rate_func = tc_rate_func,
  table_input = case_1_input,
  model_par = model_par_g,
  option_type = "Bermudan",
  I = I,
  J = J,
  I_ship = I_ship,
  X_min_override = X_min,
  X_max_override = X_max
)

cat("\nCASE 1: Original strikes\n")
cat("Value at X(0) = 20,000 (USD millions):\n")
print(round(case_1_result$value_at_spot / 1e6, 3))


# ============================================================
# Case 1: Higher strike prices
# ============================================================

case_1_input_2 <- case_1_input

case_1_input_2$exercise_strikes <- c(
  92.5e6,
  74e6,
  60e6
)

case_1_result_2 <- finite_difference_tc_pop_g(
  tc_rate_func = tc_rate_func,
  table_input = case_1_input_2,
  model_par = model_par_g,
  option_type = "Bermudan",
  I = I,
  J = J,
  I_ship = I_ship,
  X_min_override = X_min,
  X_max_override = X_max
)

cat("\nCASE 1: Higher strikes\n")
cat("Value at X(0) = 20,000 (USD millions):\n")
print(round(case_1_result_2$value_at_spot / 1e6, 3))


# ============================================================
# Extract results at selected spot rates
# ============================================================

case_1_spots <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)

case_1_values <- function(result, spots) {

  stats::approx(
    x = result$Y,
    y = result$value_matrix[1L, ],
    xout = log(spots)
  )$y / 1e6
}

case_1_table <- data.frame(
  X0 = case_1_spots,
  Original = case_1_values(case_1_result, case_1_spots),
  Higher = case_1_values(case_1_result_2, case_1_spots)
)

cat("\nCASE 1: Time-0 contract values (USD millions)\n")
print(transform(
  case_1_table,
  Original = round(Original, 3),
  Higher = round(Higher, 3)
), row.names = FALSE)


# ============================================================
# Exercise decisions at the Bermudan dates
# ============================================================

case_1_exercise_check <- function(result, spot = 20000) {

  j <- which.min(
    abs(result$Y - log(spot))
  )

  indices <- vapply(
    c(5, 10, 15),
    function(t) which.min(abs(result$time_grid - t)),
    integer(1)
  )

  data.frame(
    Time = c(5, 10, 15),
    Grid_spot = round(result$X[j], 2),
    Exercise = as.integer(result$exercise_indicator[indices, j]),
    Net_gain_USDm = round(
      (
        result$exercise_matrix[indices, j] -
          result$continuation_matrix[indices, j]
      ) / 1e6,
      3
    )
  )
}

cat("\nOriginal strikes: Exercise decisions at X = 20,000\n")
print(case_1_exercise_check(case_1_result))

cat("\nHigher strikes: Exercise decisions at X = 20,000\n")
print(case_1_exercise_check(case_1_result_2))


# ============================================================
# Figure 6: Contract values and net gains from early exercise
# ============================================================

plot_case_1_geometric <- function(
  result,
  title = "Contract Values and Net Gains - Geometric Mean Reversion",
  ylim = c(-20, 70)
) {

  X_grid <- result$X

  index_t0 <- which.min(abs(result$time_grid - 0))
  index_t5 <- which.min(abs(result$time_grid - 5))
  index_t10 <- which.min(abs(result$time_grid - 10))
  index_t15 <- which.min(abs(result$time_grid - 15))

  value_t0 <- result$value_matrix[index_t0, ] / 1e6
  value_t15 <- result$value_matrix[index_t15, ] / 1e6

  net_gain_t5 <- (
    result$exercise_matrix[index_t5, ] -
      result$continuation_matrix[index_t5, ]
  ) / 1e6

  net_gain_t10 <- (
    result$exercise_matrix[index_t10, ] -
      result$continuation_matrix[index_t10, ]
  ) / 1e6

  curve_cols <- c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3"
  )

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))

  par(
    mar = c(4.2, 6.3, 3.5, 1.5),
    mgp = c(2.2, 0.7, 0)
  )

  plot(
    NA,
    xlim = c(0, 40000),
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

  x_ticks <- seq(0, 40000, by = 5000)
  y_ticks <- pretty(ylim, n = 8)
  y_ticks <- y_ticks[y_ticks >= ylim[1] & y_ticks <= ylim[2]]

  axis(
    side = 1,
    at = x_ticks,
    labels = format(x_ticks, big.mark = ",", scientific = FALSE)
  )

  axis(
    side = 2,
    at = y_ticks,
    las = 1
  )

  abline(
    h = y_ticks[y_ticks > ylim[1] & y_ticks < ylim[2]],
    col = "grey90"
  )

  abline(
    h = 0,
    lwd = 1,
    col = "grey65"
  )

  lines(X_grid, value_t15, col = curve_cols[1], lwd = 2.5, lty = 1)
  lines(X_grid, value_t0, col = curve_cols[2], lwd = 2.5, lty = 2)
  lines(X_grid, net_gain_t5, col = curve_cols[3], lwd = 2.5, lty = 3)
  lines(X_grid, net_gain_t10, col = curve_cols[4], lwd = 2.5, lty = 4)

  mtext("Freight rate (USD/day)", side = 1, line = 2.5)
  mtext("Contract value / net gain (USD millions)", side = 2, line = 4.5)

  legend(
    "topleft",
    legend = c(
      "Contract value at t = 15",
      "Contract value at t = 0",
      "Net gain from early exercise at t = 5",
      "Net gain from early exercise at t = 10"
    ),
    col = curve_cols,
    lty = c(1, 2, 3, 4),
    lwd = 2.5,
    bty = "n"
  )
}


# ============================================================
# Save figures
# ============================================================

dir.create("figures", showWarnings = FALSE)

pdf("figures/case_1_geometric_a.pdf", width = 8, height = 6)

plot_case_1_geometric(
  case_1_result,
  title = "Bermudan Case 1 - Original Strikes",
  ylim = c(-20, 70)
)

dev.off()

pdf("figures/case_1_geometric_b.pdf", width = 8, height = 6)

plot_case_1_geometric(
  case_1_result_2,
  title = "Bermudan Case 1 - Higher Strikes",
  ylim = c(-10, 20)
)

dev.off()
