# ============================================================
# Case 1 under the OU model (Section 6.1)
# Bermudan T/C-POP: Figure 6.1 and the check of the
# continuation value at t = 10 in Section 6.1.2
# ============================================================

source("ou_finite_differences.R") 

library(beepr)


# ============================================================
# Model parameters
# ============================================================

model_par <- list(

  r = 0.05,

  theta_star = 20000,

  kappa = 0.25,

  scrap_value = 5e6,

  sigma = 5000,

  alpha = 0.5

)


# ============================================================
# Case 1 contract input
# ============================================================

case_1_input <- list(

  # Current spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # Final purchase-option maturity
  maturity = 15,

  # End of economic ship life
  remaining_ship_life = 25,

  # Bermudan purchase opportunities
  exercise_times = c(
    5,
    10,
    15
  ),

  # Corresponding purchase prices
  exercise_strikes = c(
    61e6,
    44e6,
    24e6
  )

)


# ============================================================
# Contracted T/C rate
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
# Run Bermudan finite-difference model
# ============================================================

case_1_result <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  table_input = case_1_input,
  model_par = model_par,
  option_type = "Bermudan",
  I = 1800L,
  J = 10000L,
  tail_prob = 1e-10
)

beep(sound = 4)




# ============================================================
# Compare FD continuation value at t = 10
# with closed-form European T/C-POP value
# ============================================================

# Find row corresponding to t = 10

time_10_index <- which.min(
  abs(case_1_result$time_grid - 10)
)


# Freight-rate grid from the finite-difference model

X_grid <- case_1_result$X


# ============================================================
# European T/C-POP input at t = 10
# ============================================================

european_t10_input <- list(

  # Evaluate at all FD freight-rate grid points
  spot_rate_0 = X_grid,

  # Current time
  time = 10,

  # Final purchase-option date
  maturity = 15,

  # End of ship life
  remaining_ship_life = 25,

  # Purchase price at t = 15
  strike = 24e6,

  # Existing contracted T/C rate
  previously_fixed_rate = 19750

)


# ============================================================
# European purchase-option component
# ============================================================

european_option_t10 <- make_table_4(
  model_par = model_par,
  table_input = european_t10_input
)


# ============================================================
# Remaining time-charter component
# ============================================================

european_swap_t10 <- make_table_2(
  model_par = model_par,
  table_input = european_t10_input
)


# ============================================================
# Total European T/C-POP continuation value
# ============================================================

european_total_t10 <- (
  european_option_t10[, 1] +
    european_swap_t10[, 3]
)


# ============================================================
# Finite-difference continuation value at t = 10
# ============================================================

fd_continuation_t10 <- (
  case_1_result$continuation_matrix[
    time_10_index,
  ] / 1e6
)


# ============================================================
# Comparison
# ============================================================

X_check <- 20000

fd_t10_20000 <- approx(
  x = X_grid,
  y = fd_continuation_t10,
  xout = X_check
)$y

european_t10_20000 <- approx(
  x = X_grid,
  y = european_total_t10,
  xout = X_check
)$y

comparison_20000 <- c(
  FiniteDifference = fd_t10_20000,
  European = european_t10_20000,
  Difference = fd_t10_20000 - european_t10_20000
)

print(comparison_20000)


relevant <- (
  X_grid >= 10000 &
    X_grid <= 30000
)

max_abs_difference_relevant <- max(
  abs(
    fd_continuation_t10[relevant] -
      european_total_t10[relevant]
  ),
  na.rm = TRUE
)

print(max_abs_difference_relevant)

## The differences are miniscule.



# ------------------------------------------------------------
# Plottting
# ------------------------------------------------------------

source("case_1_plot_functions.R")


dir.create(
  "figures",
  showWarnings = FALSE,
  recursive = TRUE
)


# ------------------------------------------------------------
# Original strike prices
# ------------------------------------------------------------

pdf(
  "figures/case_1_a.pdf",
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





case_1_input_2 <- list(

  # Current spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # Final purchase-option maturity
  maturity = 15,

  # End of economic ship life
  remaining_ship_life = 25,

  # Bermudan purchase opportunities
  exercise_times = c(
    5,
    10,
    15
  ),

  # Corresponding purchase prices
  exercise_strikes = c(
    92.5e6,
    74e6,
    60e6
  )

)


case_1_result_2 <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  table_input = case_1_input_2,
  model_par = model_par,
  option_type = "Bermudan",
  I = 1800L,
  J = 10000L,
  tail_prob = 1e-10
)

beep(sound = 4)


# ============================================================
# Kink of the contract value at t = 15
# ============================================================

# Find row corresponding to t = 15
index_t15 <- which.min(
  abs(case_1_result_2$time_grid - 15)
)

# Contract value at t = 15
value_t15 <- case_1_result_2$value_matrix[index_t15, ]

# Freight-rate grid
X_grid <- case_1_result_2$X

# Find first point where value becomes positive
first_positive <- which(value_t15 > 0)[1]

# Corresponding freight rate
kink_X <- X_grid[first_positive]

kink_X


# ============================================================
# Find intersection of t = 0 contract value with x-axis
# ============================================================

# Contract value at t = 0 (higher strikes, USD millions)
value_t0 <- case_1_result_2$value_matrix[1L, ] / 1e6

# Find where the sign changes
crossing_index <- which(
  value_t0[-length(value_t0)] *
  value_t0[-1] <= 0
)[1]

# Points on either side of the crossing
x1 <- X_grid[crossing_index]
x2 <- X_grid[crossing_index + 1]

y1 <- value_t0[crossing_index]
y2 <- value_t0[crossing_index + 1]

# Linear interpolation to find y = 0
x_intersection <- x1 - y1 * (x2 - x1) / (y2 - y1)

x_intersection


# ------------------------------------------------------------
# Higher strike prices
# ------------------------------------------------------------

pdf(
  "figures/case_1_b.pdf",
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
