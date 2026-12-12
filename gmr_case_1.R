# ============================================================
# Case 1 under GMR (Section 7.5)
# Figure 7.3, Table 7.4 (matched parameters) and Table 7.5
# ============================================================

source("gmr_functions.R")
source("gmr_finite_differences.R")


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
# X_max <- 65000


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




source("case_1_plot_functions.R")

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
  width = 8,
  height = 5,
  family = "Times"
)

plot_case_1(
  result = case_1_result,
  ylim = c(-20, 60),
  title = "Original strike prices",
  show_y_label = TRUE,
  show_legend = TRUE
)

dev.off()


# ------------------------------------------------------------
# Higher strike prices
# ------------------------------------------------------------

pdf(
  "figures/case_1_geometric_b.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_case_1(
  result = case_1_result_2,
  ylim = c(-10, 20),
  title = "Higher strike prices",
  show_y_label = TRUE,
  show_legend = TRUE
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
# fd_X_max <- 65000
# tail_prob <- 0.0001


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

grid_info <- data.frame(
  kappa = table_7_kappa,
  X_min = NA_real_,
  X_max = NA_real_,
  n_Y   = NA_integer_
)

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
    # tail_prob = tail_prob
  )

  # Interpolate in logarithmic freight-rate space
  table_7_bermudan_g[, k] <- approx(
    x = fd_bermudan_g$Y,
    y = fd_bermudan_g$value_matrix[1, ],
    xout = log(table_7_spot_rates)
  )$y / 1e6

  grid_info$X_min[k] <- exp(min(fd_bermudan_g$Y))
  grid_info$X_max[k] <- exp(max(fd_bermudan_g$Y))
  grid_info$n_Y[k]   <- length(fd_bermudan_g$Y)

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
    # tail_prob = tail_prob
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

# fd_bermudan_g$X_min_grid
# fd_bermudan_g$X_max_grid
# print(grid_info)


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
