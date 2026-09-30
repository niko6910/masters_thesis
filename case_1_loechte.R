# ============================================================
# Case 1 from Løchte & De Giovanni
# Bermudan-style T/C-POP
# ============================================================

source("finite_differences_functions_optimized.R") 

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
  tail_prob = 0.0001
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
  previously_fixed_rate = 20000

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



# ============================================================
# Figure 6-style plot for Bermudan Case 1
# ============================================================

pdf(
  "figures/case_1_a.pdf",
  width = 8,
  height = 6
)


{
# Freight-rate grid
X_grid <- case_1_result$X


# ============================================================
# Find rows corresponding to t = 0, 5, 10, and 15
# ============================================================

index_t0 <- which.min(
  abs(case_1_result$time_grid - 0)
)

index_t5 <- which.min(
  abs(case_1_result$time_grid - 5)
)

index_t10 <- which.min(
  abs(case_1_result$time_grid - 10)
)

index_t15 <- which.min(
  abs(case_1_result$time_grid - 15)
)


# ============================================================
# Contract value at t = 0
# ============================================================

value_t0 <- (
  case_1_result$value_matrix[
    index_t0,
  ] / 1e6
)


# ============================================================
# Contract value at t = 15
# ============================================================

value_t15 <- (
  case_1_result$value_matrix[
    index_t15,
  ] / 1e6
)


# ============================================================
# Net gain from early exercise at t = 5
# ============================================================
#
# Net gain =
# immediate exercise value - continuation value
# ============================================================

net_gain_t5 <- (
  case_1_result$exercise_matrix[
    index_t5,
  ] -
    case_1_result$continuation_matrix[
      index_t5,
    ]
) / 1e6


# ============================================================
# Net gain from early exercise at t = 10
# ============================================================

net_gain_t10 <- (
  case_1_result$exercise_matrix[
    index_t10,
  ] -
    case_1_result$continuation_matrix[
      index_t10,
    ]
) / 1e6


# ============================================================
# Plot
# ============================================================

plot(
  X_grid,
  value_t15,
  type = "l",
  lwd = 3,
  lty = 1,
  col = "#8DA0CB",
  xlab = "",
  ylab = "",
  main = "Contract Value Functions and Net Gains from Early Exercise",
  xlim = c(
    0,
    40000
  ),
  ylim = c(
    -20,
    70
  ),
  xaxs = "i",
  yaxs = "i",
  yaxt = "n"
)

# Custom y-axis
axis(
  side = 2,
  at = seq(
    -20,
    70,
    by = 10
  ),
  las = 1
)

# t = 0 contract value
lines(
  X_grid,
  value_t0,
  lwd = 3,
  lty = 2,
  col = "#66C2A5"
)

# Net gain t = 5
lines(
  X_grid,
  net_gain_t5,
  lwd = 2.5,
  lty = 3,
  col = "#FC8D62"
)

# Net gain t = 10
lines(
  X_grid,
  net_gain_t10,
  lwd = 2.5,
  lty = 3,
  col = "#E78AC3"
)

# ============================================================
# Axis labels
# ============================================================

mtext(
  "Freight rate (USD/day)",
  side = 1,
  line = 2.5
)

mtext(
  "Contract value / net gain (USD millions)",
  side = 2,
  line = 2.7
)

# ============================================================
# Zero line
# ============================================================

abline(
  h = 0,
  lty = 1,
  lwd = 1,
  col = "grey75"
)

# ============================================================
# Legend
# ============================================================

legend(
  "topleft",
  legend = c(
    "Contract value at t = 15",
    "Contract value at t = 0",
    "Net gain from early exercise at t = 5",
    "Net gain from early exercise at t = 10"
  ),
  col = c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3"
  ),
  lty = c(
    1,
    2,
    3,
    3
  ),
  lwd = c(
    3,
    3,
    2.5,
    2.5
  ),
  bty = "n"
)


}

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
  tail_prob = 0.0001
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


# ============================================================
# Figure 6-style plot for Bermudan Case 1
# ============================================================

pdf(
  "figures/case_1_b.pdf",
  width = 8,
  height = 6
)


{
# Freight-rate grid
X_grid <- case_1_result_2$X


# ============================================================
# Find rows corresponding to t = 0, 5, 10, and 15
# ============================================================

index_t0 <- which.min(
  abs(case_1_result_2$time_grid - 0)
)

index_t5 <- which.min(
  abs(case_1_result_2$time_grid - 5)
)

index_t10 <- which.min(
  abs(case_1_result_2$time_grid - 10)
)

index_t15 <- which.min(
  abs(case_1_result_2$time_grid - 15)
)


# ============================================================
# Contract value at t = 0
# ============================================================

value_t0 <- (
  case_1_result_2$value_matrix[
    index_t0,
  ] / 1e6
)


# ============================================================
# Contract value at t = 15
# ============================================================

value_t15 <- (
  case_1_result_2$value_matrix[
    index_t15,
  ] / 1e6
)


# ============================================================
# Net gain from early exercise at t = 5
# ============================================================
#
# Net gain =
# immediate exercise value - continuation value
# ============================================================

net_gain_t5 <- (
  case_1_result_2$exercise_matrix[
    index_t5,
  ] -
    case_1_result_2$continuation_matrix[
      index_t5,
    ]
) / 1e6


# ============================================================
# Net gain from early exercise at t = 10
# ============================================================

net_gain_t10 <- (
  case_1_result_2$exercise_matrix[
    index_t10,
  ] -
    case_1_result_2$continuation_matrix[
      index_t10,
    ]
) / 1e6


# ============================================================
# Plot
# ============================================================

plot(
  X_grid,
  value_t15,
  type = "l",
  lwd = 3,
  lty = 1,
  col = "#8DA0CB",
  xlab = "",
  ylab = "",
  main = "Contract Value Functions and Net Gains from Early Exercise",
  xlim = c(
    0,
    40000
  ),
  ylim = c(
    -10,
    20
  ),
  xaxs = "i",
  yaxs = "i",
  yaxt = "n"
)

# Custom y-axis
axis(
  side = 2,
  at = seq(
    -10,
    20,
    by = 5
  ),
  las = 1
)

grid(
  nx = NULL,
  ny = NULL,
  lty = 1,
  lwd = 0.5,
  col = "grey90"
)

# t = 0 contract value
lines(
  X_grid,
  value_t0,
  lwd = 2,
  lty = 1,
  col = "#66C2A5"
)

# Net gain t = 5
lines(
  X_grid,
  net_gain_t5,
  lwd = 2,
  lty = 5,
  col = "#FC8D62"
)

# Net gain t = 10
lines(
  X_grid,
  net_gain_t10,
  lwd = 2,
  lty = 5,
  col = "#E78AC3"
)

# ============================================================
# Axis labels
# ============================================================

mtext(
  "Freight rate (USD/day)",
  side = 1,
  line = 2.5
)

mtext(
  "Contract value / net gain (USD millions)",
  side = 2,
  line = 2.7
)

# ============================================================
# Zero line
# ============================================================

abline(
  h = 0,
  lty = 1,
  lwd = 1,
  col = "grey75"
)

# ============================================================
# Legend
# ============================================================

legend(
  "topleft",
  legend = c(
    "Contract value at t = 15",
    "Contract value at t = 0",
    "Net gain from early exercise at t = 5",
    "Net gain from early exercise at t = 10"
  ),
  col = c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3"
  ),
  lty = c(
    1,
    1,
    5,
    5 
  ),
  lwd = c(
    3,
    3,
    2,
    2
  ),
  bty = "n"
)


}

dev.off()













# ============================================================
# Replication of Table 7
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
# Empty result matrices
# ============================================================

table_7_bermudan <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

table_7_european <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)


rownames(table_7_bermudan) <- table_7_spot_rates
colnames(table_7_bermudan) <- table_7_kappa

rownames(table_7_european) <- table_7_spot_rates
colnames(table_7_european) <- table_7_kappa


# ============================================================
# Present value of the fixed charter payments
# ============================================================
#
# Year 1-5:   27,450
# Year 6-10:  22,600
# Year 11-15: 19,750
# ============================================================

days_in_year <- 360

pv_fixed_tc <- days_in_year * (

  27450 *
    A_func(
      5,
      model_par$r
    ) +

  exp(
    -model_par$r * 5
  ) *
    22600 *
    A_func(
      5,
      model_par$r
    ) +

  exp(
    -model_par$r * 10
  ) *
    19750 *
    A_func(
      5,
      model_par$r
    )

) / 1e6

table_7_X_used <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

rownames(table_7_X_used) <- table_7_spot_rates
colnames(table_7_X_used) <- table_7_kappa


# ============================================================
# Run once for each value of kappa
# ============================================================

for (k in seq_along(table_7_kappa)) {

  current_kappa <- table_7_kappa[k]


  # ----------------------------------------------------------
  # Change only kappa
  # ----------------------------------------------------------

  model_par_k <- model_par

  model_par_k$kappa <- current_kappa


  # ----------------------------------------------------------
  # Keep X(0) = theta* for construction of the FD grid
  # ----------------------------------------------------------

  table_input_k <- case_1_input

  table_input_k$spot_rate_0 <- 20000


  # ==========================================================
  # Bermudan T/C-POP
  # ==========================================================

  fd_result <- finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    table_input = table_input_k,
    model_par = model_par_k,
    option_type = "Bermudan",
    I = 1800L,
    J = 10000L,
    tail_prob = 0.0000025
  )
  # beep(sound = 4)

  # # Make sure all Table 7 freight rates lie inside the grid

  # if (
  #   min(fd_result$X) > min(table_7_spot_rates) ||
  #     max(fd_result$X) < max(table_7_spot_rates)
  # ) {

  #   stop(
  #     paste0(
  #       "FD grid does not cover all Table 7 spot rates for kappa = ",
  #       current_kappa
  #     )
  #   )

  # }


  # ----------------------------------------------------------
  # Extract C(X,0) at the Table 7 spot freight rates
  # ----------------------------------------------------------

  table_7_bermudan[, k] <- approx(
    x = fd_result$X,
    y = fd_result$value_matrix[1, ],
    xout = table_7_spot_rates
  )$y / 1e6

  # # ----------------------------------------------------------
  # # Find the nearest grid points to the Table 7 spot freight rates
  # # ----------------------------------------------------------

  # nearest_idx <- sapply(
  #   table_7_spot_rates,
  #   function(x_target) {
  #     which.min(
  #       abs(fd_result$X - x_target)
  #     )
  #   }
  # )

  # table_7_bermudan[, k] <- (
  #   fd_result$value_matrix[
  #     1,
  #     nearest_idx
  #   ] / 1e6
  # )

  # table_7_X_used[, k] <- fd_result$X[
  #   nearest_idx
  # ]

  # ==========================================================
  # European T/C-POP
  # ==========================================================
  #
  # Same contract, except purchase is only possible at t = 15.
  # ==========================================================

  european_input <- list(

    spot_rate_0 = table_7_spot_rates,

    time = case_1_input$time,

    maturity = case_1_input$maturity,

    remaining_ship_life =
      case_1_input$remaining_ship_life,

    strike =
      case_1_input$exercise_strikes[
        length(case_1_input$exercise_strikes)
      ]

  )


  # ----------------------------------------------------------
  # European purchase-option component
  # ----------------------------------------------------------

  european_option <- make_table_4(
    model_par = model_par_k,
    table_input = european_input
  )[, 1]


  # ----------------------------------------------------------
  # Value of receiving the floating freight rate
  # ----------------------------------------------------------

  pv_floating <- days_in_year * V_flow_func(
    X = table_7_spot_rates,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    theta_star = model_par_k$theta_star,
    kappa = model_par_k$kappa,
    r = model_par_k$r
  ) / 1e6


  # ----------------------------------------------------------
  # European total contract value
  # ----------------------------------------------------------

  table_7_european[, k] <- (
    pv_floating -
      pv_fixed_tc +
      european_option
  )


  # fd_result is very large, so remove it before next kappa

  rm(fd_result)

  gc()

}
beep(sound = 4)

# ============================================================
# Round results
# ============================================================

table_7_bermudan <- round(
  table_7_bermudan,
  digits = 3
)

table_7_european <- round(
  table_7_european,
  digits = 3
)

# print(table_7_X_used)

print(table_7_bermudan)

print(table_7_european)




european_fd_input <- list(

  spot_rate_0 = 20000,

  time = 0,

  maturity = 15,

  remaining_ship_life = 25,

  exercise_times = c(
    15
  ),

  exercise_strikes = c(
    24e6
  )

)


european_fd_result <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  table_input = european_fd_input,
  model_par = model_par_k,
  option_type = "Bermudan",
  I = 1800L,
  J = 10000L,
  tail_prob = 0.000001
)

beep(sound = 4)

approx(
  x = european_fd_result$X,
  y = european_fd_result$value_matrix[1, ],
  xout = table_7_spot_rates
)$y / 1e6








table_7_bermudan_test <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

table_7_european_test <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)


rownames(table_7_bermudan_test) <- table_7_spot_rates
colnames(table_7_bermudan_test) <- table_7_kappa

rownames(table_7_european_test) <- table_7_spot_rates
colnames(table_7_european_test) <- table_7_kappa

fd_test_result <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func,
  table_input = table_input_k,
  model_par = model_par_k,
  option_type = "Bermudan",
  I = 1800L,
  J = 10000L,
  tail_prob = 1e-7,       # ignored because bounds supplied
  X_min_override = -15000,
  X_max_override = 50000
)

table_7_bermudan_test[, k] <- approx(
  x = fd_test_result$X,
  y = fd_test_result$value_matrix[1, ],
  xout = table_7_spot_rates
)$y / 1e6


range(fd_test_result$X)

fd_test_result$x_min
fd_test_result$x_max



# 1. Is exercise really certain at t = 5?
idx_5 <- which.min(
  abs(fd_test_result$time_grid - 5)
)

range(
  fd_test_result$exercise_matrix[idx_5, ] -
    fd_test_result$continuation_matrix[idx_5, ],
  na.rm = TRUE
)






# kappa_check <- c(0.25, 0.50, 0.75, 1.00)

# exercise_gain_t5 <- sapply(
#   kappa_check,
#   function(kappa_value) {

#     model_par_k <- model_par
#     model_par_k$kappa <- kappa_value

#     fd <- finite_difference_tc_pop(
#       tc_rate_func = tc_rate_func,
#       table_input = table_input_k,
#       model_par = model_par_k,
#       option_type = "Bermudan",
#       I = 1800L,
#       J = 10000L,
#       X_min_override = -15000,
#       X_max_override = 50000
#     )

#     idx_5 <- which.min(
#       abs(fd$time_grid - 5)
#     )

#     c(
#       min = min(
#         fd$exercise_matrix[idx_5, ] -
#           fd$continuation_matrix[idx_5, ],
#         na.rm = TRUE
#       ),
#       max = max(
#         fd$exercise_matrix[idx_5, ] -
#           fd$continuation_matrix[idx_5, ],
#         na.rm = TRUE
#       )
#     ) / 1e6
#   }
# )

# exercise_gain_t5