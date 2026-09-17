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


# ============================================================
# Sensitivity analysis inputs
# ============================================================

kappa_values <- c(
  0.25,
  0.50,
  0.75,
  1.00
)

fixed_rates <- c(
  20000
)


# ============================================================
# Run finite-difference models across kappa values
# ============================================================

fd_kappa_results <- lapply(
  kappa_values,
  function(kappa_value) {

    # Create local model parameters
    model_par_i <- model_par
    model_par_i$kappa <- kappa_value


    # Recalculate strike at maturity
    strike_at_mat_i <- ship_value_func(
      X = table_6_input$spot_rate_0,
      time = table_6_input$maturity,
      scrap_time = table_6_input$remaining_ship_life,
      model_par = model_par_i
    )


    # Create strike function for this scenario
    strike_func_i <- make_linear_strike_func(
      strike_at_0 = table_6_input$strike_at_0,
      strike_at_mat = strike_at_mat_i,
      maturity = table_6_input$maturity
    )


    # Run all T/C rates
    results_i <- lapply(
      fixed_rates,
      function(rate) {

        tc_rate_func <- make_constant_tc_rate_func(
          fixed_rate = rate
        )

        finite_difference_tc_pop(
          tc_rate_func = tc_rate_func,
          strike_func = strike_func_i,
          table_input = table_6_input,
          model_par = model_par_i,
          tail_prob = 0.0001
        )

      }
    )

    names(results_i) <- as.character(
      fixed_rates
    )

    results_i

  }
)

names(fd_kappa_results) <- paste0(
  "kappa_",
  kappa_values
)

beep(sound = 8)



# ============================================================
# Plot kappa sensitivity
# ============================================================

plot_kappa_comparison <- function(
  fd_kappa_results,
  tc_rate,
  ylim = c(0, 45000),
  title = NULL,
  show_bounds = FALSE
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

  curve_cols <- rep(
    curve_cols,
    length.out = length(fd_kappa_results)
  )


  # ----------------------------------------------------------
  # Extract kappa values from list names
  # ----------------------------------------------------------

  kappa_values <- as.numeric(
    sub(
      "kappa_",
      "",
      names(fd_kappa_results)
    )
  )


  # ----------------------------------------------------------
  # Extract selected T/C contract
  # ----------------------------------------------------------

  tc_rate_name <- as.character(
    tc_rate
  )

  selected_results <- lapply(
    fd_kappa_results,
    function(x) {
      x[[tc_rate_name]]
    }
  )


  # ----------------------------------------------------------
  # Plot title
  # ----------------------------------------------------------

  if (is.null(title)) {

    title <- paste0(
      "Critical Freight Rate Curves for T/C Rate = ",
      format(
        tc_rate,
        big.mark = ",",
        scientific = FALSE
      )
    )

  }


  # ----------------------------------------------------------
  # Plot settings
  # ----------------------------------------------------------

  par(
    mar = c(4.2, 6.2, 3.5, 1.5),
    mgp = c(2.2, 0.7, 0)
  )


  # ==========================================================
  # Empty plot
  # ==========================================================

  plot(
    NA,
    xlim = range(
      selected_results[[1]]$time_grid
    ),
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
      min(selected_results[[1]]$time_grid),
      max(selected_results[[1]]$time_grid),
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
  # Horizontal guide lines
  # ==========================================================

  abline(
    h = y_ticks[
      y_ticks > ylim[1] &
        y_ticks < ylim[2]
    ],
    col = "grey90",
    lty = 1
  )


  # ==========================================================
  # Exercise boundary curves
  # ==========================================================

  for (i in seq_along(selected_results)) {

    lines(
      selected_results[[i]]$time_grid,
      selected_results[[i]]$exercise_boundary,
      col = curve_cols[i],
      lwd = 2.5
    )

  }


  # ==========================================================
  # Optional finite-difference bounds
  # ==========================================================

  if (show_bounds) {

    for (i in seq_along(selected_results)) {

      abline(
        h = selected_results[[i]]$x_min,
        col = curve_cols[i],
        lty = 3
      )

      abline(
        h = selected_results[[i]]$x_max,
        col = curve_cols[i],
        lty = 3
      )

    }

  }


  # ==========================================================
  # Legend
  # ==========================================================

  legend(
    "topright",
    legend = paste0(
      "kappa = ",
      kappa_values
    ),
    col = curve_cols,
    lwd = 2.5,
    bty = "n",
    inset = 0.02
  )
}


plot_kappa_comparison(
  fd_kappa_results = fd_kappa_results,
  tc_rate = 20000,
  show_bounds = TRUE
)









# ============================================================
# Sensitivity analysis inputs
# ============================================================

kappa_values <- c(
  0.25,
  0.50,
  0.75,
  1.00
)

fixed_rate <- 20000


# ============================================================
# Run finite-difference models across kappa values
# ============================================================

fd_kappa_results <- lapply(
  kappa_values,
  function(kappa_value) {

    # Create local model parameters
    model_par_i <- model_par
    model_par_i$kappa <- kappa_value


    # Recalculate strike at maturity
    strike_at_mat_i <- ship_value_func(
      X = table_6_input$spot_rate_0,
      time = table_6_input$maturity,
      scrap_time = table_6_input$remaining_ship_life,
      model_par = model_par_i
    )


    # Create strike function for this scenario
    strike_func_i <- make_linear_strike_func(
      strike_at_0 = table_6_input$strike_at_0,
      strike_at_mat = strike_at_mat_i,
      maturity = table_6_input$maturity
    )


    # Constant contractual T/C rate
    tc_rate_func <- make_constant_tc_rate_func(
      fixed_rate = fixed_rate
    )


    # Run finite-difference model
    finite_difference_tc_pop(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func_i,
      table_input = table_6_input,
      model_par = model_par_i,
      tail_prob = 0.0001
    )

  }
)

names(fd_kappa_results) <- paste0(
  "kappa_",
  kappa_values
)

beep(sound = 8)



# ============================================================
# Plot kappa sensitivity
# ============================================================

plot_kappa_comparison <- function(
  fd_kappa_results,
  fixed_rate,
  ylim = c(0, 45000),
  title = NULL,
  show_bounds = FALSE
) {

  curve_cols <- c(
    "#8DA0CB",
    "#66C2A5",
    "#FC8D62",
    "#E78AC3",
    "#A6D854",
    "#FFD92F"
  )

  curve_cols <- rep(
    curve_cols,
    length.out = length(fd_kappa_results)
  )


  kappa_values <- as.numeric(
    sub(
      "kappa_",
      "",
      names(fd_kappa_results)
    )
  )


  if (is.null(title)) {

    title <- paste0(
      "Critical Freight Rate Curves for T/C Rate = ",
      format(
        fixed_rate,
        big.mark = ",",
        scientific = FALSE
      )
    )

  }


  par(
    mar = c(4.2, 6.2, 3.5, 1.5),
    mgp = c(2.2, 0.7, 0)
  )


  plot(
    NA,
    xlim = range(fd_kappa_results[[1]]$time_grid),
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


  axis(
    side = 1,
    at = seq(
      min(fd_kappa_results[[1]]$time_grid),
      max(fd_kappa_results[[1]]$time_grid),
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


  abline(
    h = y_ticks[
      y_ticks > ylim[1] &
        y_ticks < ylim[2]
    ],
    col = "grey90",
    lty = 1
  )


  for (i in seq_along(fd_kappa_results)) {

    lines(
      fd_kappa_results[[i]]$time_grid,
      fd_kappa_results[[i]]$exercise_boundary,
      col = curve_cols[i],
      lwd = 2.5
    )

  }


  if (show_bounds) {

    for (i in seq_along(fd_kappa_results)) {

      abline(
        h = fd_kappa_results[[i]]$x_min,
        col = curve_cols[i],
        lty = 3
      )

      abline(
        h = fd_kappa_results[[i]]$x_max,
        col = curve_cols[i],
        lty = 3
      )

    }

  }


  legend(
    "topright",
    legend = paste0(
      "kappa = ",
      kappa_values
    ),
    col = curve_cols,
    lwd = 2.5,
    bty = "n",
    inset = 0.02
  )
}

graphics.off()

plot_kappa_comparison(
  fd_kappa_results = fd_kappa_results,
  fixed_rate = fixed_rate,
  show_bounds = TRUE
)

pdf(
  "figures/kappa_sensitivity_tc_rate_20000.pdf",
  width = 8,
  height = 5
)

plot_kappa_comparison(
  fd_kappa_results = fd_kappa_results,
  fixed_rate = fixed_rate,
  show_bounds = FALSE
)

dev.off()
