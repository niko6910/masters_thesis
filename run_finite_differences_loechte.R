# ============================================================
# Run finite-difference examples from Løchte & De Giovanni
# ============================================================

# source("finite_differences_functions.R")
source("finite_differences_functions_optimized.R")

library(beepr)

# ============================================================
# Model parameters
# ============================================================

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,

  # Speed of mean reversion
  kappa = 0.25,

  # Scrap value of the ship
  scrap_value = 5e6,

  # Freight-rate volatility
  sigma = 5000,

  # Crank-Nicolson weight
  alpha = 0.5

)


# ============================================================
# Table 6 / Figure 4 input
# ============================================================

table_6_input <- list(

  # Current daily spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # Maturity of purchase option
  maturity = 5,

  # Scrap date / remaining economic life of ship
  remaining_ship_life = 25,

  # Strike price at time 0
  strike_at_0 = 102e6

)


# ============================================================
# Strike structure
# ============================================================

# In Løchte's Figure 4 / Table 6 example, the strike at maturity
# is set equal to the expected ship value at maturity in the
# baseline case.

strike_at_mat <- ship_value_func(
  X = table_6_input$spot_rate_0,
  time = table_6_input$maturity,
  scrap_time = table_6_input$remaining_ship_life,
  model_par = model_par
)


# Create linear strike function K(t)

strike_func <- make_linear_strike_func(
  strike_at_0 = table_6_input$strike_at_0,
  strike_at_mat = strike_at_mat,
  maturity = table_6_input$maturity
)


# # ============================================================
# # Run all Figure 4 contracts
# # ============================================================

# fixed_rates <- c(
#   19500,
#   20000,
#   22500,
#   25000
# )


# fd_results <- lapply(
#   fixed_rates,
#   function(rate) {

#     tc_rate_func <- make_constant_tc_rate_func(
#       fixed_rate = rate
#     )

#     finite_difference_tc_pop(
#       tc_rate_func = tc_rate_func,
#       strike_func = strike_func,
#       table_input = table_6_input,
#       model_par = model_par,
#       tail_prob = 0.0001,
#     )

#   }
# )
# beep(sound = 8)

# names(fd_results) <- as.character(
#   fixed_rates
# )






# ============================================================
# Plot exercise boundaries
# ============================================================

plot_exercise_boundaries <- function(
  fd_results,
  title = "Critical Freight Rate Curves for Pure American T/C-POP",
  ylim = c(0, 45000)
) {

  # Soft pastel colour palette
  curve_cols <- c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3",
    "#A6D854",
    "#FFD92F"
  )

  # Repeat colours if there are more curves than colours
  curve_cols <- rep(
    curve_cols,
    length.out = length(fd_results)
  )

  par(
    mar = c(4.2, 6.2, 3.5, 1.5),
    mgp = c(2.2, 0.7, 0)
  )

  # ==========================================================
  # Empty plot
  # ==========================================================

  plot(
    NA,
    xlim = range(fd_results[[1]]$time_grid),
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

  # ==========================================================
  # Axes
  # ==========================================================

  axis(
    side = 1,
    at = seq(
      min(fd_results[[1]]$time_grid),
      max(fd_results[[1]]$time_grid),
      by = 1
    )
  )

  y_ticks <- seq(
    ylim[1],
    ylim[2],
    by = 5000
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

  mtext(
    "Time (years)",
    side = 1,
    line = 2.4
  )

  mtext(
    "Critical freight rate (USD/day)",
    side = 2,
    line = 4.6
  )

  # ==========================================================
  # Grid lines
  # ==========================================================

  abline(
    h = y_ticks[y_ticks > ylim[1] & y_ticks < ylim[2]],
    col = "grey90",
    lty = 1
  )

  # ==========================================================
  # Exercise boundary curves
  # ==========================================================

  for (i in seq_along(fd_results)) {

    lines(
      fd_results[[i]]$time_grid,
      fd_results[[i]]$exercise_boundary,
      col = curve_cols[i],
      lwd = 2.5
    )

  }

  # ==========================================================
  # Legend
  # ==========================================================

  legend(
    "topright",
    legend = paste0(
      "T/C rate = ",
      format(
        as.numeric(names(fd_results)),
        big.mark = ",",
        scientific = FALSE
      )
    ),
    col = curve_cols,
    lwd = 2.5,
    bty = "n",
    inset = 0.02
  )
}



# ============================================================
# Define Figure 4 T/C rates
# ============================================================

fixed_rates <- c(
  19500,
  20000,
  22500,
  25000,
  30000
)


# ============================================================
# Run finite-difference models for all T/C rates
# ============================================================

fd_results <- lapply(
  fixed_rates,
  function(rate) {

    tc_rate_func <- make_constant_tc_rate_func(
      fixed_rate = rate
    )

    finite_difference_tc_pop(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par,
      I = 1800L,
      J = 10000L,
      tail_prob = 0.0001
    )

  }
)

names(fd_results) <- as.character(
  fixed_rates
)

beep(sound = 8)


# ============================================================
# Inspect selected outputs
# ============================================================

strike_at_mat / 1e6


ship_value_func(
  X = table_6_input$spot_rate_0,
  time = table_6_input$time,
  scrap_time = table_6_input$remaining_ship_life,
  model_par = model_par
) / 1e6


fd_results[["19500"]]$exercise_boundary[1]

fd_results[["20000"]]$exercise_boundary[1]

fd_results[["22500"]]$exercise_boundary[1]

fd_results[["25000"]]$exercise_boundary[1]




# ============================================================
# Preview exercise boundary plot
# ============================================================

graphics.off()

plot_exercise_boundaries(
  fd_results
)


# ============================================================
# Save exercise boundary plot
# ============================================================

pdf(
  "figures/critical_freight_rate_curves.pdf",
  width = 8,
  height = 5
)

plot_exercise_boundaries(
  fd_results
)

dev.off()


# ============================================================
# Replication of Table 6
# ============================================================

fixed_rates <- c(
  19500,
  20000,
  22500,
  25000,
  30000
)

spot_rates <- c(
  2000,
  5000,
  10000,
  15000,
  20000,
  25000,
  30000
)


# ============================================================
# Run FD model once for each T/C rate
# ============================================================

fd_table6_results <- lapply(
  fixed_rates,
  function(rate) {

    tc_rate_func <- make_constant_tc_rate_func(
      fixed_rate = rate
    )

    finite_difference_tc_pop(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par,
      I = 1800L,
      J = 10000L,
      tail_prob = 0.0001
    )

  }
)

names(fd_table6_results) <- as.character(
  fixed_rates
)

beep(sound = 8)


# ============================================================
# Extract time-0 values for all spot rates
# ============================================================

table6_values <- sapply(
  fd_table6_results,
  function(result) {

    approx(
      x = result$X,
      y = result$value_matrix[1, ],
      xout = spot_rates
    )$y / 1e6

  }
)


# Add labels

rownames(table6_values) <- spot_rates
colnames(table6_values) <- fixed_rates


# Match L&G presentation

table6_values <- round(
  table6_values,
  digits = 3
)

print(table6_values)




# ============================================================
# European T/C-POP values for Table 6
# ============================================================

table_6_european_input <- table_6_input

table_6_european_input$spot_rate_0 <- spot_rates
table_6_european_input$strike <- strike_at_mat
table_6_european_input$previously_fixed_rate <- fixed_rates


# European purchase-option component

table_6_european_option <- make_table_4(
  model_par = model_par,
  table_input = table_6_european_input
)


# Time-charter component

table_6_european_swap <- make_table_2(
  model_par = model_par,
  table_input = table_6_european_input
)


# Total European T/C-POP value

table_6_european <- (
  table_6_european_option +
    table_6_european_swap[
      ,
      3:ncol(table_6_european_swap)
    ]
)


rownames(table_6_european) <- spot_rates
colnames(table_6_european) <- fixed_rates

table_6_european <- round(
  table_6_european,
  digits = 3
)

print(table_6_european)
