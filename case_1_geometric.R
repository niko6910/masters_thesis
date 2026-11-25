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
  ylim = c(-20, 70),
  show_y_label = TRUE,
  show_legend = TRUE
) {

  # ============================================================
  # Extract results
  # ============================================================

  X_grid <- result$X

  index_t0 <- which.min(
    abs(result$time_grid - 0)
  )

  index_t5 <- which.min(
    abs(result$time_grid - 5)
  )

  index_t10 <- which.min(
    abs(result$time_grid - 10)
  )

  index_t15 <- which.min(
    abs(result$time_grid - 15)
  )


  # Contract values
  value_t0 <- (
    result$value_matrix[index_t0, ] / 1e6
  )

  value_t15 <- (
    result$value_matrix[index_t15, ] / 1e6
  )


  # Net gains from early exercise
  net_gain_t5 <- (
    result$exercise_matrix[index_t5, ] -
      result$continuation_matrix[index_t5, ]
  ) / 1e6

  net_gain_t10 <- (
    result$exercise_matrix[index_t10, ] -
      result$continuation_matrix[index_t10, ]
  ) / 1e6


  # ============================================================
  # Plot settings
  # ============================================================

  curve_cols <- c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3"
  )

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  par(
    mar = if (show_y_label) {
      c(4.2, 5.4, 0.5, 1.8)
    } else {
      c(4.2, 3.3, 0.5, 1.8)
    },
    mgp = c(2.3, 0.7, 0),
    cex.axis = 1.15
  )


  # ============================================================
  # Empty plot
  # ============================================================

  plot(
    NA,
    xlim = c(0, 40000),
    ylim = ylim,
    xlab = "",
    ylab = "",
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    bty = "l"
  )


  # ============================================================
  # Axes
  # ============================================================

  x_ticks <- seq(
    from = 0,
    to = 40000,
    by = 10000
  )

  y_ticks <- pretty(
    ylim,
    n = 8
  )

  y_ticks <- y_ticks[
    y_ticks >= ylim[1] &
      y_ticks <= ylim[2]
  ]


  # X-axis
  axis(
    side = 1,
    at = x_ticks,
    labels = format(
      x_ticks,
      big.mark = ",",
      scientific = FALSE
    )
  )


  # Y-axis ticks on both figures
  axis(
    side = 2,
    at = y_ticks,
    las = 1
  )


  # ============================================================
  # Grid lines
  # ============================================================

  abline(
    h = y_ticks,
    col = "grey90",
    lwd = 0.5
  )

  abline(
    v = x_ticks,
    col = "grey93",
    lwd = 0.5
  )

  # Zero line
  abline(
    h = 0,
    col = "grey65",
    lwd = 1
  )


  # ============================================================
  # Contract value at t = 15
  # ============================================================

  lines(
    X_grid,
    value_t15,
    col = curve_cols[1],
    lwd = 2.5,
    lty = 1
  )


  # ============================================================
  # Contract value at t = 0
  # ============================================================

  lines(
    X_grid,
    value_t0,
    col = curve_cols[2],
    lwd = 2.5,
    lty = 1
  )


  # ============================================================
  # Net gain from early exercise at t = 5
  # ============================================================

  lines(
    X_grid,
    net_gain_t5,
    col = curve_cols[3],
    lwd = 2.5,
    lty = 1
  )


  # ============================================================
  # Net gain from early exercise at t = 10
  # ============================================================

  lines(
    X_grid,
    net_gain_t10,
    col = curve_cols[4],
    lwd = 2.5,
    lty = 1
  )


  # ============================================================
  # Axis labels
  # ============================================================

  mtext(
    "Freight rate (USD/day)",
    side = 1,
    line = 2.7,
    cex = 1.1
  )

  if (show_y_label) {

    mtext(
      "Contract value / net gain (USD millions)",
      side = 2,
      line = 3.7,
      cex = 1.1
    )

  }


  # ============================================================
  # Legend
  # ============================================================

  if (show_legend) {

    legend(
      "topleft",
      legend = c(
        "Value at t = 15",
        "Value at t = 0",
        "Net gain at t = 5",
        "Net gain at t = 10"
      ),
      col = curve_cols,
      lty = 1,
      lwd = 2.5,
      cex = 1.05,
      bty = "n",
      inset = 0.02
    )

  }

}


# ============================================================
# Save figures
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
  "figures/case_1_geometric_a.pdf",
  width = 7,
  height = 5
)

plot_case_1_geometric(
  result = case_1_result,
  ylim = c(-20, 70),
  show_y_label = TRUE,
  show_legend = TRUE
)

dev.off()


# ------------------------------------------------------------
# Higher strike prices
# ------------------------------------------------------------

pdf(
  "figures/case_1_geometric_b.pdf",
  width = 7,
  height = 5
)

plot_case_1_geometric(
  result = case_1_result_2,
  ylim = c(-10, 20),
  show_y_label = FALSE,
  show_legend = FALSE
)

dev.off()





# ============================================================
# Table 7: Bermudan and European T/C-POP under GMR
# ============================================================

table_7_spot_rates <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)

table_7_kappa <- c(
  0.25,
  0.50,
  0.75,
  1.00
)


# ============================================================
# Numerical settings
# ============================================================

fd_I <- 1800L
fd_J <- 10000L
fd_I_ship <- 1200L

fd_X_min <- 1
fd_X_max <- 100000


# ============================================================
# Empty result matrices
# ============================================================

table_7_bermudan_g <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

table_7_european_g <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

rownames(table_7_bermudan_g) <- table_7_spot_rates
colnames(table_7_bermudan_g) <- table_7_kappa

rownames(table_7_european_g) <- table_7_spot_rates
colnames(table_7_european_g) <- table_7_kappa


# ============================================================
# Calculate values for each kappa
# ============================================================

for (k in seq_along(table_7_kappa)) {

  current_kappa <- table_7_kappa[k]

  cat("\nCalculating kappa =", current_kappa, "\n")


  # ----------------------------------------------------------
  # Match geometric parameters to arithmetic OU
  # ----------------------------------------------------------

  matched_k <- match_geometric_parameters(
    kappa = current_kappa,
    theta_star = 20000,
    sigma = 5000
  )

  model_par_g_k <- c(
    list(
      r = model_par_g$r,
      scrap_value = model_par_g$scrap_value,
      alpha = model_par_g$alpha
    ),
    matched_k
  )


  # ==========================================================
  # 1. Bermudan T/C-POP
  # ==========================================================

  bermudan_input <- case_1_input

  bermudan_input$spot_rate_0 <- 20000

  fd_bermudan_g <- finite_difference_tc_pop_g(
    tc_rate_func = tc_rate_func,
    table_input = bermudan_input,
    model_par = model_par_g_k,
    option_type = "Bermudan",
    I = fd_I,
    J = fd_J,
    I_ship = fd_I_ship,
    X_min_override = fd_X_min,
    X_max_override = fd_X_max
  )

  # Interpolate in logarithmic freight-rate space
  table_7_bermudan_g[, k] <- approx(
    x = fd_bermudan_g$Y,
    y = fd_bermudan_g$value_matrix[1, ],
    xout = log(table_7_spot_rates)
  )$y / 1e6

  rm(fd_bermudan_g)
  gc(verbose = FALSE)


  # ==========================================================
  # 2. European T/C-POP
  # ==========================================================
  # Same contract, but purchase is only possible at t = 15
  # ==========================================================

  european_input <- case_1_input

  european_input$spot_rate_0 <- 20000

  european_input$exercise_times <- c(15)

  european_input$exercise_strikes <- c(24e6)

  fd_european_g <- finite_difference_tc_pop_g(
    tc_rate_func = tc_rate_func,
    table_input = european_input,
    model_par = model_par_g_k,
    option_type = "Bermudan",
    I = fd_I,
    J = fd_J,
    I_ship = fd_I_ship,
    X_min_override = fd_X_min,
    X_max_override = fd_X_max
  )

  # Interpolate in logarithmic freight-rate space
  table_7_european_g[, k] <- approx(
    x = fd_european_g$Y,
    y = fd_european_g$value_matrix[1, ],
    xout = log(table_7_spot_rates)
  )$y / 1e6

  rm(fd_european_g)
  gc(verbose = FALSE)

}


# ============================================================
# Results
# ============================================================

cat("\nTable 7: Bermudan T/C-POP under GMR\n")
print(round(table_7_bermudan_g, 3))

cat("\nTable 7: European T/C-POP under GMR\n")
print(round(table_7_european_g, 3))




# ============================================================
# Value of early exercise
# ============================================================

table_7_early_exercise_g <- (
  table_7_bermudan_g -
    table_7_european_g
)

cat("\nBermudan minus European (USD millions)\n")
print(round(table_7_early_exercise_g, 3))


# ============================================================
# Change in Bermudan value between spot rates
# ============================================================

table_7_bermudan_diff_g <- apply(
  table_7_bermudan_g,
  2,
  diff
)

rownames(table_7_bermudan_diff_g) <- paste0(
  table_7_spot_rates[-length(table_7_spot_rates)],
  " - ",
  table_7_spot_rates[-1]
)

cat("\nChanges in Bermudan contract values\n")
print(round(table_7_bermudan_diff_g, 3))



# ============================================================
# Check optimal exercise at t = 5 for all kappa values in bermudan case
# ============================================================

exercise_t5_table <- matrix(
  NA,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa),
  dimnames = list(table_7_spot_rates, table_7_kappa)
)

for (k in seq_along(table_7_kappa)) {

  matched_k <- match_geometric_parameters(
    kappa = table_7_kappa[k],
    theta_star = 20000,
    sigma = 5000
  )

  model_par_k <- c(
    list(
      r = 0.05,
      scrap_value = 5e6,
      alpha = 0.5
    ),
    matched_k
  )

  result_k <- finite_difference_tc_pop_g(
    tc_rate_func = tc_rate_func,
    table_input = case_1_input,
    model_par = model_par_k,
    option_type = "Bermudan",
    I = fd_I,
    J = fd_J,
    I_ship = fd_I_ship,
    X_min_override = fd_X_min,
    X_max_override = fd_X_max
  )

  index_t5 <- which.min(
    abs(result_k$time_grid - 5)
  )

  net_gain_t5 <- (
    result_k$exercise_matrix[index_t5, ] -
      result_k$continuation_matrix[index_t5, ]
  )

  exercise_t5_table[, k] <- as.integer(
    approx(
      x = result_k$Y,
      y = net_gain_t5,
      xout = log(table_7_spot_rates)
    )$y >= 0
  )

  rm(result_k)
  gc(verbose = FALSE)
}

print(exercise_t5_table)





# ============================================================
# Table 7: Check European exercise at t = 15
# ============================================================

european_exercise_t15 <- matrix(
  NA_integer_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

european_ship_values_t15 <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

rownames(european_exercise_t15) <- table_7_spot_rates
colnames(european_exercise_t15) <- table_7_kappa

rownames(european_ship_values_t15) <- table_7_spot_rates
colnames(european_ship_values_t15) <- table_7_kappa


# ============================================================
# Calculate terminal exercise values for each kappa
# ============================================================

for (k in seq_along(table_7_kappa)) {

  # Match geometric parameters
  matched_k <- match_geometric_parameters(
    kappa = table_7_kappa[k],
    theta_star = 20000,
    sigma = 5000
  )

  model_par_k <- c(
    list(
      r = model_par_g$r,
      scrap_value = model_par_g$scrap_value,
      alpha = model_par_g$alpha
    ),
    matched_k
  )


  # ----------------------------------------------------------
  # Calculate ship values at t = 15
  # ----------------------------------------------------------

  for (i in seq_along(table_7_spot_rates)) {

    ship_value <- ship_value_g_func(
      X = table_7_spot_rates[i],
      time = 15,
      scrap_time = 25,
      model_par = model_par_k
    )

    european_ship_values_t15[i, k] <- ship_value / 1e6

    # Exercise if ship value exceeds the strike
    european_exercise_t15[i, k] <- as.integer(
      ship_value > 24e6
    )

  }

}


# ============================================================
# Results
# ============================================================

cat("\nShip values at t = 15 (USD millions)\n")
print(round(european_ship_values_t15, 3))

cat("\nEuropean exercise decisions at t = 15\n")
print(european_exercise_t15)
