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



# ============================================================
# Figure 6: Contract values and net gains from early exercise
# ============================================================

plot_case_1 <- function(
  result,
  ylim = c(-20, 70),
  title = NULL,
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

  # Colours from the colour guideline
  curve_cols <- c(
    "#59C1E1",   # Gard blue:  value at t = 15
    "#002855",   # Navy:       value at t = 0
    "#FF9B14",   # Orange:     net gain at t = 5
    "#CD2D50"    # Maroon red: net gain at t = 10
  )

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  # Bottom margin makes room for the legend below the x-axis
  # label, top margin for the title
  par(
    mar = c(
      if (show_legend) 6.6 else 4.2,
      if (show_y_label) 5.4 else 3.3,
      if (is.null(title)) 0.5 else 2.4,
      1.8
    ),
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

  # abline(
  #   h = y_ticks,
  #   col = "grey90",
  #   lwd = 0.5
  # )

  # abline(
  #   v = x_ticks,
  #   col = "grey93",
  #   lwd = 0.5
  # )

    usr <- par("usr")

  # Horizontal grid lines, including the one at the top edge
  segments(
    x0 = usr[1], x1 = usr[2],
    y0 = y_ticks,
    col = "grey90",
    lwd = 0.5,
    xpd = TRUE
  )

  # Vertical grid lines, including the one at the right edge
  segments(
    x0 = x_ticks,
    y0 = usr[3], y1 = usr[4],
    col = "grey93",
    lwd = 0.5,
    xpd = TRUE
  )

  # Zero line
  abline(
    h = 0,
    col = "grey65",
    lwd = 1
  )


  # ============================================================
  # Curves (all solid)
  # ============================================================

  # Contract value at t = 15
  lines(
    X_grid,
    value_t15,
    col = curve_cols[1],
    lwd = 2.5,
    lty = 1
  )

  # Contract value at t = 0
  lines(
    X_grid,
    value_t0,
    col = curve_cols[2],
    lwd = 2.5,
    lty = 1
  )

  # Net gain from early exercise at t = 5
  lines(
    X_grid,
    net_gain_t5,
    col = curve_cols[3],
    lwd = 2.5,
    lty = 1
  )

  # Net gain from early exercise at t = 10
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
      "Contract value / net gain (USD million)",
      side = 2,
      line = 3.7,
      cex = 1.1
    )

  }


  # ============================================================
  # Title
  # ============================================================

  if (!is.null(title)) {

    mtext(
      title,
      side = 3,
      line = 0.8,
      cex = 1.35,
      font = 1
    )

  }


  # ============================================================
  # Legend: one row below the x-axis label
  # ============================================================

  if (show_legend) {

    usr <- par("usr")

    # Top of the legend 4.1 text lines below the plot area
    y_legend <- grconvertY(
      grconvertY(usr[3], "user", "inches") - 4.1 * par("csi"),
      "inches",
      "user"
    )

    # Centred on the whole figure (not only the plot area), so the
    # one-row legend has the full width available
    legend(
      x = grconvertX(0.5, "ndc", "user"),
      y = y_legend,
      xjust = 0.5,
      yjust = 1,
      legend = c(
        expression(paste("Value at ", italic(t), " = 15")),
        expression(paste("Value at ", italic(t), " = 0")),
        expression(paste("Net gain at ", italic(t), " = 5")),
        expression(paste("Net gain at ", italic(t), " = 10"))
      ),
      col = curve_cols,
      lty = 1,
      lwd = 2.5,
      cex = 1,
      horiz = TRUE,
      bty = "n",
      seg.len = 1.8,
      x.intersp = 0.5,
      text.width = NA,
      xpd = NA
    )

  }

}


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
# Table 7: Bermudan and European T/C-POP
# Finite differences + European closed-form benchmark
# ============================================================

# ------------------------------------------------------------
# Numerical settings (Loechte replication)
# ------------------------------------------------------------

fd_I <- 1200L
fd_J <- 1000L
fd_tail_prob <- 3e-7

# TRUE = signs printed in Løchte's Appendix C.3
# FALSE = mathematically correct approximation
fd_use_loechte_C3 <- TRUE

# # ------------------------------------------------------------
# # Numerical settings (My setup)
# # ------------------------------------------------------------

# fd_I <- 1800L
# fd_J <- 10000L
# fd_tail_prob <- 1e-10

# # TRUE = signs printed in Løchte's Appendix C.3
# # FALSE = mathematically correct approximation
# fd_use_loechte_C3 <- FALSE

# ------------------------------------------------------------
# Empty result matrices
# ------------------------------------------------------------

make_result_matrix <- function() {
  matrix(
    NA_real_,
    nrow = length(table_7_spot_rates),
    ncol = length(table_7_kappa),
    dimnames = list(
      as.character(table_7_spot_rates),
      as.character(table_7_kappa)
    )
  )
}

table_7_bermudan <- make_result_matrix()

table_7_european <- make_result_matrix()

table_7_european_closed <- make_result_matrix()


# ============================================================
# Present value of fixed charter payments
# ============================================================

days_in_year <- 360

pv_fixed_tc <- days_in_year * (

  27450 *
    A_func(5, model_par$r) +

  exp(-model_par$r * 5) *
    22600 *
    A_func(5, model_par$r) +

  exp(-model_par$r * 10) *
    19750 *
    A_func(5, model_par$r)

) / 1e6


# ============================================================
# Run once for each kappa
# ============================================================

for (k in seq_along(table_7_kappa)) {

  current_kappa <- table_7_kappa[k]

  # ----------------------------------------------------------
  # Model parameters
  # ----------------------------------------------------------

  model_par_k <- model_par
  model_par_k$kappa <- current_kappa


  # ----------------------------------------------------------
  # Common grid centered at theta*
  # ----------------------------------------------------------

  table_input_k <- case_1_input
  table_input_k$spot_rate_0 <- model_par_k$theta_star


  # ==========================================================
  # 1. Bermudan contract: finite differences
  # ==========================================================

  fd_bermudan <- finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    table_input = table_input_k,
    model_par = model_par_k,
    option_type = "Bermudan",
    I = fd_I,
    J = fd_J,
    tail_prob = fd_tail_prob,
    use_loechte_C3 = fd_use_loechte_C3
  )

  table_7_bermudan[, k] <- approx(
    x = fd_bermudan$X,
    y = fd_bermudan$value_matrix[1, ],
    xout = table_7_spot_rates
  )$y / 1e6

  rm(fd_bermudan)
  gc(verbose = FALSE)


  # ==========================================================
  # 2. European contract: finite differences
  # ==========================================================
  # European = Bermudan with exercise only at t = 15
  # ==========================================================

  european_input_k <- case_1_input

  european_input_k$spot_rate_0 <- model_par_k$theta_star

  european_input_k$exercise_times <-
    case_1_input$maturity

  european_input_k$exercise_strikes <-
    tail(case_1_input$exercise_strikes, 1)


  fd_european <- finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    table_input = european_input_k,
    model_par = model_par_k,
    option_type = "Bermudan",
    I = fd_I,
    J = fd_J,
    tail_prob = fd_tail_prob,
    use_loechte_C3 = fd_use_loechte_C3
  )

  table_7_european[, k] <- approx(
    x = fd_european$X,
    y = fd_european$value_matrix[1, ],
    xout = table_7_spot_rates
  )$y / 1e6

  rm(fd_european)
  gc(verbose = FALSE)


  # ==========================================================
  # 3. European contract: closed-form solution
  # ==========================================================
  # Total value =
  # PV(floating freight earnings)
  # - PV(fixed charter payments)
  # + European purchase option
  # ==========================================================

  european_input_closed <- list(
    spot_rate_0 = table_7_spot_rates,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    remaining_ship_life =
      case_1_input$remaining_ship_life,
    strike = tail(case_1_input$exercise_strikes, 1)
  )


  # European purchase-option value (USD millions)

  european_option <- make_table_4(
    model_par = model_par_k,
    table_input = european_input_closed
  )[, 1]


  # PV of floating freight earnings (USD millions)

  pv_floating <- days_in_year * V_flow_func(
    X = table_7_spot_rates,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    theta_star = model_par_k$theta_star,
    kappa = model_par_k$kappa,
    r = model_par_k$r
  ) / 1e6


  # Total European contract value (USD millions)

  table_7_european_closed[, k] <- (
    pv_floating -
      pv_fixed_tc +
      european_option
  )

}

beep(sound = 4)


# ============================================================
# Results
# ============================================================

cat("\nBermudan - Finite Differences\n")
print(round(table_7_bermudan, 3))

cat("\nEuropean - Finite Differences\n")
print(round(table_7_european, 3))

cat("\nEuropean - Closed Form\n")
print(round(table_7_european_closed, 3))


# ============================================================
# Differences: FD minus closed form (USD millions)
# ============================================================

table_7_european_diff <- (
  table_7_european -
    table_7_european_closed
)

cat("\nEuropean FD minus Closed Form\n")
print(round(table_7_european_diff, 3))



# ============================================================
# Changes in Bermudan contract values
# ============================================================

table_7_bermudan_diff <- apply(
  table_7_bermudan,
  2,
  diff
)

rownames(table_7_bermudan_diff) <- paste0(
  table_7_spot_rates[-length(table_7_spot_rates)],
  " - ",
  table_7_spot_rates[-1]
)

print(round(table_7_bermudan_diff, 3))





## Value at t = 0 of always purchasing the ship at t = 5 no matter the spot freight rate. 
# This is a simple check of the model's output.
# Parameters
X_0 <- 5000

model_par_k <- model_par
model_par_k$kappa <- 1

# Value of always purchasing the ship at t = 5
C_buy_at_5 <- ship_value_func(
  X = X_0,
  time = 0,
  scrap_time = 25,
  model_par = model_par_k
) -
  360 * 27450 * A_func(5, model_par_k$r) -
  exp(-5 * model_par_k$r) * 61e6

# Value in USD millions
round(C_buy_at_5 / 1e6, 3)




# # ============================================================
# # Empty result matrices
# # ============================================================

# table_7_bermudan <- matrix(
#   NA_real_,
#   nrow = length(table_7_spot_rates),
#   ncol = length(table_7_kappa)
# )

# table_7_european <- matrix(
#   NA_real_,
#   nrow = length(table_7_spot_rates),
#   ncol = length(table_7_kappa)
# )


# rownames(table_7_bermudan) <- table_7_spot_rates
# colnames(table_7_bermudan) <- table_7_kappa

# rownames(table_7_european) <- table_7_spot_rates
# colnames(table_7_european) <- table_7_kappa


# # ============================================================
# # Present value of the fixed charter payments
# # ============================================================
# #
# # Year 1-5:   27,450
# # Year 6-10:  22,600
# # Year 11-15: 19,750
# # ============================================================

# days_in_year <- 360

# pv_fixed_tc <- days_in_year * (

#   27450 *
#     A_func(
#       5,
#       model_par$r
#     ) +

#   exp(
#     -model_par$r * 5
#   ) *
#     22600 *
#     A_func(
#       5,
#       model_par$r
#     ) +

#   exp(
#     -model_par$r * 10
#   ) *
#     19750 *
#     A_func(
#       5,
#       model_par$r
#     )

# ) / 1e6

# table_7_X_used <- matrix(
#   NA_real_,
#   nrow = length(table_7_spot_rates),
#   ncol = length(table_7_kappa)
# )

# rownames(table_7_X_used) <- table_7_spot_rates
# colnames(table_7_X_used) <- table_7_kappa


# # ============================================================
# # Run once for each value of kappa
# # ============================================================

# for (k in seq_along(table_7_kappa)) {

#   current_kappa <- table_7_kappa[k]


#   # ----------------------------------------------------------
#   # Change only kappa
#   # ----------------------------------------------------------

#   model_par_k <- model_par

#   model_par_k$kappa <- current_kappa


#   # ----------------------------------------------------------
#   # Keep X(0) = theta* for construction of the FD grid
#   # ----------------------------------------------------------

#   table_input_k <- case_1_input

#   table_input_k$spot_rate_0 <- 20000


#   # ==========================================================
#   # Bermudan T/C-POP
#   # ==========================================================

#   fd_result <- finite_difference_tc_pop(
#     tc_rate_func = tc_rate_func,
#     table_input = table_input_k,
#     model_par = model_par_k,
#     option_type = "Bermudan",
#     # My setup
#     # I = 1800L,
#     # J = 10000L,
#     # tail_prob = 1e-10,     # ignored if bounds supplied
#     # Loechtes potential setup
#     I = 1200L,
#     J = 1000L,
#     tail_prob = 3e-7,
#     use_loechte_C3 = TRUE
#   )
#   # beep(sound = 4)


#   # ----------------------------------------------------------
#   # Extract C(X,0) at the Table 7 spot freight rates
#   # ----------------------------------------------------------

#   table_7_bermudan[, k] <- approx(
#     x = fd_result$X,
#     y = fd_result$value_matrix[1, ],
#     xout = table_7_spot_rates
#   )$y / 1e6

#   # ==========================================================
#   # European T/C-POP
#   # ==========================================================
#   #
#   # Same contract, except purchase is only possible at t = 15.
#   # ==========================================================

#   european_input <- list(

#     spot_rate_0 = table_7_spot_rates,

#     time = case_1_input$time,

#     maturity = case_1_input$maturity,

#     remaining_ship_life =
#       case_1_input$remaining_ship_life,

#     strike =
#       case_1_input$exercise_strikes[
#         length(case_1_input$exercise_strikes)
#       ]

#   )


#   # ----------------------------------------------------------
#   # European purchase-option component
#   # ----------------------------------------------------------

#   european_option <- make_table_4(
#     model_par = model_par_k,
#     table_input = european_input
#   )[, 1]


#   # ----------------------------------------------------------
#   # Value of receiving the floating freight rate
#   # ----------------------------------------------------------

#   pv_floating <- days_in_year * V_flow_func(
#     X = table_7_spot_rates,
#     time = case_1_input$time,
#     maturity = case_1_input$maturity,
#     theta_star = model_par_k$theta_star,
#     kappa = model_par_k$kappa,
#     r = model_par_k$r
#   ) / 1e6


#   # ----------------------------------------------------------
#   # European total contract value
#   # ----------------------------------------------------------

#   table_7_european[, k] <- (
#     pv_floating -
#       pv_fixed_tc +
#       european_option
#   )


#   # fd_result is very large, so remove it before next kappa

#   rm(fd_result)

#   gc()

# } 
# beep(sound = 4)

# # ============================================================
# # Round results
# # ============================================================

# table_7_bermudan <- round(
#   table_7_bermudan,
#   digits = 3
# )

# table_7_european <- round(
#   table_7_european,
#   digits = 3
# )

# # print(table_7_X_used)

# print(table_7_bermudan)

# print(table_7_european)


# # Calculate vertical differences for each kappa
# table_7_bermudan_diff <- apply(
#   table_7_bermudan,
#   2,
#   diff
# )

# # Label rows by the change in X(0)
# rownames(table_7_bermudan_diff) <- paste0(
#   table_7_spot_rates[-length(table_7_spot_rates)],
#   " - ",
#   table_7_spot_rates[-1]
# )

# print(round(table_7_bermudan_diff, 3))



# european_fd_input <- list(

#   spot_rate_0 = 20000,

#   time = 0,

#   maturity = 15,

#   remaining_ship_life = 25,

#   exercise_times = c(
#     15
#   ),

#   exercise_strikes = c(
#     24e6
#   )

# )


# european_fd_result <- finite_difference_tc_pop(
#   tc_rate_func = tc_rate_func,
#   table_input = european_fd_input,
#   model_par = model_par_k,
#   option_type = "Bermudan",
#   I = 1200L,
#   J = 1000L,
#   tail_prob = 3e-7,
#   use_loechte_C3 = TRUE
# )

# beep(sound = 4)

# approx(
#   x = european_fd_result$X,
#   y = european_fd_result$value_matrix[1, ],
#   xout = table_7_spot_rates
# )$y / 1e6






# # ============================================================
# # European Table 7 using finite differences
# # With incorrect Appendix C.3 signs
# # ============================================================

# table_7_european_fd <- matrix(
#   NA_real_,
#   nrow = length(table_7_spot_rates),
#   ncol = length(table_7_kappa)
# )

# rownames(table_7_european_fd) <- table_7_spot_rates
# colnames(table_7_european_fd) <- table_7_kappa


# for (k in seq_along(table_7_kappa)) {

#   # Model parameters
#   model_par_k <- model_par
#   model_par_k$kappa <- table_7_kappa[k]

#   # European contract input
#   european_input_k <- case_1_input

#   european_input_k$spot_rate_0 <- 20000

#   # Only exercise at maturity
#   european_input_k$exercise_times <- 15
#   european_input_k$exercise_strikes <- 24e6

#   # Solve European contract using Bermudan solver
#   fd_european <- finite_difference_tc_pop(
#     tc_rate_func = tc_rate_func,
#     table_input = european_input_k,
#     model_par = model_par_k,
#     option_type = "Bermudan",
#     I = 1200L,
#     J = 1000L,
#     tail_prob = 3e-7,
#     use_loechte_C3 = TRUE
#   )

#   # Extract values
#   table_7_european_fd[, k] <- approx(
#     x = fd_european$X,
#     y = fd_european$value_matrix[1, ],
#     xout = table_7_spot_rates
#   )$y / 1e6

#   rm(fd_european)
#   gc(verbose = FALSE)
# }

# print(round(table_7_european_fd, 3))

