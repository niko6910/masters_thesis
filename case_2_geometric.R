# ============================================================
# Case 2 from Løchte & De Giovanni under geometric mean reversion
# American T/C-POP with and without extension/exit opportunities
#
# Outputs:
#   1. figures/case_2_geometric_original.pdf
#   2. figures/case_2_geometric_higher_strikes.pdf
#   3. Four Table 8 valuation matrices (USD millions)
#   4. Four corresponding CSV files in tables/
#   5. Two optional extension-value tables
#
# Use this script in the same project folder as:
#   geometric_functions.R
#   finite_differences_functions_geometric.R
#   geometric_ship_cn.R
# ============================================================

source("geometric_functions.R")
source("finite_differences_functions_geometric.R")


# ============================================================
# Model parameters: match stationary freight-rate moments
# ============================================================

kappa_ou <- 0.05
theta_ou <- 9000
sigma_ou <- 3000

matched <- match_geometric_parameters(
  kappa = kappa_ou,
  theta_star = theta_ou,
  sigma = sigma_ou
)

model_par_g <- c(
  list(
    r = 0.05,
    scrap_value = 1e6,
    alpha = 0.5
  ),
  matched
)

cat("\nCase 2: Matched GMR model parameters\n")
print(model_par_g)


# ============================================================
# Numerical settings
# ============================================================

I <- 2880L
J <- 10000L
I_ship <- 1200L

# Fixed bounds keep the numerical grid identical across scenarios.
X_min <- 1
X_max <- 300000

# These inputs are aligned exactly with the annual exercise/exit dates.
stopifnot(I %% 8L == 0L)


# ============================================================
# Contract specifications
# ============================================================

case_2_input <- list(
  spot_rate_0 = 9000,
  time = 0,
  maturity = 8,
  remaining_ship_life = 25,
  exercise_start_time = 3,
  extension_times = c(5, 6, 7)
)


# ============================================================
# Contracted daily T/C rates, USD/day
# ============================================================

tc_rate_func <- function(t) {

  if (t < 2) {
    return(15000)
  } else if (t < 3) {
    return(11000)
  } else if (t < 5) {
    return(10000)
  } else if (t < 6) {
    return(13000)
  } else if (t < 7) {
    return(13500)
  } else {
    return(14000)
  }
}


# ============================================================
# Strike functions: original and higher strikes
# ============================================================

strike_times <- 3:8

strike_jpy <- c(
  2.70, 2.57, 2.44, 2.31, 2.18, 2.05
) * 1e9

strike_displacement_jpy <- 1.7e9

make_case_2_strike_func <- function(usd_jpy, displaced = FALSE) {

  if (length(usd_jpy) != 1L || !is.finite(usd_jpy) || usd_jpy <= 0) {
    stop("usd_jpy must be a positive, finite exchange rate.")
  }

  strike_jpy_use <- if (displaced) {
    strike_jpy + strike_displacement_jpy
  } else {
    strike_jpy
  }

  strike_usd <- strike_jpy_use / usd_jpy

  K_3 <- strike_usd[1L]
  K_8 <- strike_usd[length(strike_usd)]

  function(t) {
    K_3 + (K_8 - K_3) * (t - 3) / (8 - 3)
  }
}


# ============================================================
# Table 8 settings
# ============================================================

table_8_spot_rates <- c(
  2500, 5000, 7500, 10000,
  12500, 15000, 17500, 20000
)

table_8_exchange_rates <- c(100, 110, 120)

# Figure 9-style exercise boundary plots use USD/JPY = 110.
figure_exchange_rate <- 110

stopifnot(figure_exchange_rate %in% table_8_exchange_rates)
stopifnot(all(table_8_spot_rates > X_min))
stopifnot(all(table_8_spot_rates < X_max))


# ============================================================
# Allocate four Table 8 matrices (USD millions)
# ============================================================

empty_table_8 <- function() {
  matrix(
    NA_real_,
    nrow = length(table_8_spot_rates),
    ncol = length(table_8_exchange_rates),
    dimnames = list(
      as.character(table_8_spot_rates),
      as.character(table_8_exchange_rates)
    )
  )
}

table_8_actual_with_extension_g <- empty_table_8()
table_8_actual_without_extension_g <- empty_table_8()
table_8_displaced_with_extension_g <- empty_table_8()
table_8_displaced_without_extension_g <- empty_table_8()


# ============================================================
# Run one case, extract time-0 values and boundary information
# ============================================================

run_case_2_g <- function(strike_func, with_extension = TRUE) {

  input_case <- case_2_input

  if (!with_extension) {
    input_case$extension_times <- NULL
  }

  result <- finite_difference_tc_pop_g(
    tc_rate_func = tc_rate_func,
    strike_func = strike_func,
    table_input = input_case,
    model_par = model_par_g,
    option_type = "American",
    I = I,
    J = J,
    I_ship = I_ship,
    X_min_override = X_min,
    X_max_override = X_max
  )

  if (
    min(table_8_spot_rates) <= min(result$X) ||
    max(table_8_spot_rates) >= max(result$X)
  ) {
    stop("The FD freight-rate grid does not cover all Table 8 spot rates.")
  }

  # Time-0 values must be interpolated on the logarithmic Y-grid.
  table_values <- stats::approx(
    x = result$Y,
    y = result$value_matrix[1L, ],
    xout = log(table_8_spot_rates)
  )$y / 1e6

  if (any(!is.finite(table_values))) {
    stop("Non-finite Table 8 values. Inspect the finite-difference run.")
  }

  # Retain only small objects needed for tables and plots.
  output <- list(
    values = table_values,
    value_at_spot = result$value_at_spot / 1e6,
    time_grid = result$time_grid,
    exercise_boundary = result$exercise_boundary,
    stop_boundary = result$stop_boundary,
    x_min = result$x_min,
    x_max = result$x_max
  )

  rm(result)
  gc(verbose = FALSE)

  output
}


# ============================================================
# Run each Table 8 scenario at each exchange rate
# 3 exchange rates x 4 specifications = 12 FD runs total
# Figures reuse USD/JPY = 110 results; no extra FD runs.
# ============================================================

figure_data_actual_g <- NULL
figure_data_displaced_g <- NULL

for (j in seq_along(table_8_exchange_rates)) {

  usd_jpy <- table_8_exchange_rates[j]

  cat("\n============================================================\n")
  cat("Case 2 GMR | USD/JPY =", usd_jpy, "\n")
  cat("============================================================\n")

  actual_strike_func <- make_case_2_strike_func(
    usd_jpy = usd_jpy,
    displaced = FALSE
  )

  displaced_strike_func <- make_case_2_strike_func(
    usd_jpy = usd_jpy,
    displaced = TRUE
  )

  # ----------------------------------------------------------
  # 1. Original strikes WITH extension options
  # ----------------------------------------------------------

  cat("Original strikes, WITH extensions\n")

  actual_with <- run_case_2_g(
    strike_func = actual_strike_func,
    with_extension = TRUE
  )

  table_8_actual_with_extension_g[, j] <- actual_with$values

  # ----------------------------------------------------------
  # 2. Original strikes WITHOUT extension options
  # ----------------------------------------------------------

  cat("Original strikes, WITHOUT extensions\n")

  actual_without <- run_case_2_g(
    strike_func = actual_strike_func,
    with_extension = FALSE
  )

  table_8_actual_without_extension_g[, j] <- actual_without$values

  # ----------------------------------------------------------
  # 3. Higher strikes WITH extension options
  # ----------------------------------------------------------

  cat("Higher strikes, WITH extensions\n")

  displaced_with <- run_case_2_g(
    strike_func = displaced_strike_func,
    with_extension = TRUE
  )

  table_8_displaced_with_extension_g[, j] <- displaced_with$values

  # ----------------------------------------------------------
  # 4. Higher strikes WITHOUT extension options
  # ----------------------------------------------------------

  cat("Higher strikes, WITHOUT extensions\n")

  displaced_without <- run_case_2_g(
    strike_func = displaced_strike_func,
    with_extension = FALSE
  )

  table_8_displaced_without_extension_g[, j] <- displaced_without$values

  # ----------------------------------------------------------
  # Retain the boundary curves for the two figures (USD/JPY=110)
  # ----------------------------------------------------------

  if (usd_jpy == figure_exchange_rate) {

    figure_data_actual_g <- list(
      with_extension = actual_with,
      without_extension = actual_without
    )

    figure_data_displaced_g <- list(
      with_extension = displaced_with,
      without_extension = displaced_without
    )
  }

  rm(
    actual_with,
    actual_without,
    displaced_with,
    displaced_without
  )

  gc(verbose = FALSE)
}


# ============================================================
# Table 8: Extension-option value (WITH minus WITHOUT)
# ============================================================

table_8_extension_premium_actual_g <- (
  table_8_actual_with_extension_g -
    table_8_actual_without_extension_g
)

table_8_extension_premium_displaced_g <- (
  table_8_displaced_with_extension_g -
    table_8_displaced_without_extension_g
)

# Allow small numerical differences, but flag material violations
# of the principle that an extra option cannot reduce value.
if (min(
  table_8_extension_premium_actual_g,
  table_8_extension_premium_displaced_g
) < -0.01) {
  warning("Extension options appear to reduce value materially. Check results.")
}


# ============================================================
# Print Table 8 results (USD millions)
# ============================================================

cat("\nTABLE 8 - Original strikes, WITH extension options (USDm)\n")
print(round(table_8_actual_with_extension_g, 3))

cat("\nTABLE 8 - Original strikes, WITHOUT extension options (USDm)\n")
print(round(table_8_actual_without_extension_g, 3))

cat("\nTABLE 8 - Higher strikes, WITH extension options (USDm)\n")
print(round(table_8_displaced_with_extension_g, 3))

cat("\nTABLE 8 - Higher strikes, WITHOUT extension options (USDm)\n")
print(round(table_8_displaced_without_extension_g, 3))

cat("\nExtension-option value - Original strikes (USDm)\n")
print(round(table_8_extension_premium_actual_g, 3))

cat("\nExtension-option value - Higher strikes (USDm)\n")
print(round(table_8_extension_premium_displaced_g, 3))


table_8_results_g <- list(
  actual_with_extension = table_8_actual_with_extension_g,
  actual_without_extension = table_8_actual_without_extension_g,
  displaced_with_extension = table_8_displaced_with_extension_g,
  displaced_without_extension = table_8_displaced_without_extension_g,
  extension_premium_actual = table_8_extension_premium_actual_g,
  extension_premium_displaced = table_8_extension_premium_displaced_g
)


# ============================================================
# Save Table 8 matrices as CSV files
# ============================================================

dir.create("tables", showWarnings = FALSE, recursive = TRUE)

for (table_name in names(table_8_results_g)) {

  write.csv(
    x = round(table_8_results_g[[table_name]], 6),
    file = file.path("tables", paste0("case_2_g_", table_name, ".csv")),
    row.names = TRUE
  )
}


# # ============================================================
# # Plotting helper: Case 2 exercise and extension boundaries
# # ============================================================

# plot_case_2_geometric <- function(
#     with_extension,
#     without_extension,
#     y_limits = NULL,
#     show_y_label = TRUE,
#     show_legend = TRUE
# ) {

#   times <- with_extension$time_grid

#   if (!isTRUE(all.equal(times, without_extension$time_grid))) {
#     stop("The two results must share the same time grid.")
#   }

#   upper_curve <- with_extension$exercise_boundary
#   lower_curve <- without_extension$exercise_boundary

#   stop_indices <- which(is.finite(with_extension$stop_boundary))
#   stop_times <- times[stop_indices]
#   stop_values <- with_extension$stop_boundary[stop_indices]

#   if (is.null(y_limits)) {
#     visible_values <- c(
#       upper_curve,
#       lower_curve,
#       stop_values
#     )
#     visible_values <- visible_values[is.finite(visible_values)]

#     if (!length(visible_values)) {
#       stop("No finite exercise or stop boundaries available for plotting.")
#     }

#     # Include zero and provide some room above the highest boundary.
#     y_max <- max(visible_values)
#     y_limits <- c(0, max(1000, y_max * 1.12))
#   }

#   if (any(!is.finite(y_limits)) || diff(y_limits) <= 0) {
#     stop("Invalid y_limits.")
#   }

#   curve_cols <- c(
#     "#8DA0CB",
#     "#FC8D62"
#   )

#   old_par <- par(no.readonly = TRUE)
#   on.exit(par(old_par))

#   par(
#     mar = if (show_y_label) {
#       c(4.2, 5.4, 0.5, 2.0)
#     } else {
#       c(4.2, 3.3, 0.5, 2.0)
#     },
#     mgp = c(2.3, 0.7, 0),
#     cex.axis = 1.1
#   )

#   plot(
#     NA,
#     xlim = c(0, 8),
#     ylim = y_limits,
#     xlab = "",
#     ylab = "",
#     xaxs = "i",
#     yaxs = "i",
#     xaxt = "n",
#     yaxt = "n",
#     bty = "l"
#   )

#   x_ticks <- 0:8
#   y_ticks <- pretty(y_limits, n = 8)
#   y_ticks <- y_ticks[y_ticks >= y_limits[1] & y_ticks <= y_limits[2]]

#   axis(side = 1, at = x_ticks)

#   axis(
#     side = 2,
#     at = y_ticks,
#     labels = format(y_ticks, big.mark = ",", scientific = FALSE),
#     las = 1
#   )

#   abline(h = y_ticks, col = "grey90", lwd = 0.5)
#   abline(v = x_ticks, col = "grey93", lwd = 0.5)

#   # Purchase-option exercise begins at t=3.
#   abline(v = 3, col = "grey65", lty = 2, lwd = 1)

#   lines(
#     x = times,
#     y = upper_curve,
#     col = curve_cols[1],
#     lwd = 2.5
#   )

#   lines(
#     x = times,
#     y = lower_curve,
#     col = curve_cols[2],
#     lty = 2,
#     lwd = 2.5
#   )

#   # Stopping boundaries only exist at extension opportunities.
#   # A missing boundary is not plotted as zero.
#   if (length(stop_times)) {

#     points(
#       x = stop_times,
#       y = stop_values,
#       pch = 16,
#       cex = 0.9
#     )

#     segments(
#       x0 = stop_times,
#       y0 = y_limits[1],
#       x1 = stop_times,
#       y1 = stop_values,
#       col = "grey55",
#       lty = 3
#     )

#     text(
#       x = stop_times,
#       y = stop_values,
#       labels = format(round(stop_values), big.mark = ","),
#       pos = 3,
#       cex = 0.8,
#       xpd = FALSE
#     )
#   }

#   mtext(
#     "Time (years)",
#     side = 1,
#     line = 2.7,
#     cex = 1.1
#   )

#   if (show_y_label) {
#     mtext(
#       "Critical freight rate (USD/day)",
#       side = 2,
#       line = 3.8,
#       cex = 1.1
#     )
#   }

#   if (show_legend) {
#     legend(
#       "topright",
#       legend = c(
#         "With extension options",
#         "Without extension options",
#         "Stopping boundary (extensions)"
#       ),
#       col = c(curve_cols, "black"),
#       lty = c(1, 2, 0),
#       pch = c(NA, NA, 16),
#       lwd = c(2.5, 2.5, NA),
#       bty = "n",
#       cex = 0.95,
#       inset = 0.02
#     )
#   }
# }


# # ============================================================
# # Save the two Figure 9-style plots
# # ============================================================

# dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# if (is.null(figure_data_actual_g) || is.null(figure_data_displaced_g)) {
#   stop("No USD/JPY=110 results were retained for plotting.")
# }

# pdf(
#   "figures/case_2_geometric_original.pdf",
#   width = 8,
#   height = 5.5
# )

# plot_case_2_geometric(
#   with_extension = figure_data_actual_g$with_extension,
#   without_extension = figure_data_actual_g$without_extension,
#   show_y_label = TRUE,
#   show_legend = TRUE
# )

# dev.off()


# pdf(
#   "figures/case_2_geometric_higher_strikes.pdf",
#   width = 8,
#   height = 5.5
# )

# plot_case_2_geometric(
#   with_extension = figure_data_displaced_g$with_extension,
#   without_extension = figure_data_displaced_g$without_extension,
#   show_y_label = TRUE,
#   show_legend = TRUE
# )

# dev.off()



# ============================================================
# Figure 9: Critical freight-rate curves under GMR
# ============================================================

plot_case_2_geometric <- function(
  with_extension,
  without_extension,
  ylim = c(0, 4000),
  show_y_label = TRUE,
  show_legend = TRUE
) {

  # ============================================================
  # Extract results
  # ============================================================

  time_grid <- with_extension$time_grid

  exercise_with <- with_extension$exercise_boundary

  exercise_without <- without_extension$exercise_boundary


  # Stopping boundaries at extension dates
  stop_idx <- which(
    !is.na(with_extension$stop_boundary)
  )

  stop_times <- time_grid[stop_idx]

  stop_values <- with_extension$stop_boundary[stop_idx]


  # ============================================================
  # Plot settings
  # ============================================================

  curve_cols <- c(
    "#8DA0CB",
    "#FC8D62"
  )

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  # par(
  #   mar = if (show_y_label) {
  #     c(4.2, 5.4, 0.5, 2.0)
  #   } else {
  #     c(4.2, 3.3, 0.5, 2.0)
  #   },
  #   mgp = c(2.3, 0.7, 0),
  #   cex.axis = 1.15
  # )
  par(
  mar = if (show_y_label) {
    c(4.2, 5.4, 0.5, 2.0)
  } else {
    c(4.2, 4.6, 0.5, 2.0)
  },
  mgp = c(2.3, 0.7, 0),
  cex.axis = 1.15
)


  # ============================================================
  # Empty plot
  # ============================================================

  plot(
    NA,
    xlim = c(0, 8),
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

  x_ticks <- 0:8

  y_ticks <- pretty(
    ylim,
    n = 8
  )

  y_ticks <- y_ticks[
    y_ticks >= ylim[1] &
      y_ticks <= ylim[2]
  ]


  axis(
    side = 1,
    at = x_ticks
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


  # Start of American exercise period
  abline(
    v = 3,
    col = "grey65",
    lty = 2,
    lwd = 1
  )


  # ============================================================
  # Exercise boundary WITH extension options
  # ============================================================

  lines(
    time_grid,
    exercise_with,
    col = curve_cols[1],
    lwd = 2.5,
    lty = 1
  )

  # # ============================================================
  # # Mark exercise boundaries exactly at extension dates
  # # ============================================================

  # exercise_at_extensions <- with_extension$exercise_boundary[
  #   stop_idx
  # ]

  # points(
  #   stop_times,
  #   exercise_at_extensions,
  #   pch = 1,
  #   cex = 1.1,
  #   lwd = 1.5,
  #   col = curve_cols[2]
  # )


  # ============================================================
  # Exercise boundary WITHOUT extension options
  # ============================================================

  lines(
    time_grid,
    exercise_without,
    col = curve_cols[2],
    lwd = 2.5,
    lty = 2
  )


  # ============================================================
  # Stopping boundaries at t = 5, 6, 7
  # ============================================================

  if (length(stop_times) > 0) {

    segments(
      x0 = stop_times,
      y0 = 0,
      x1 = stop_times,
      y1 = stop_values,
      col = "grey60",
      lty = 3,
      lwd = 1
    )

    points(
      stop_times,
      stop_values,
      pch = 16,
      cex = 0.9,
      col = "black"
    )

    text(
      x = stop_times,
      y = stop_values,
      labels = format(
        round(stop_values),
        big.mark = ",",
        scientific = FALSE
      ),
      pos = 3,
      offset = 0.6,
      cex = 0.85
    )

  }


  # ============================================================
  # Axis labels
  # ============================================================

  mtext(
    "Time (years)",
    side = 1,
    line = 2.7,
    cex = 1.1
  )

  if (show_y_label) {

    mtext(
      "Critical freight rate (USD/day)",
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
        "With extension options",
        "Without extension options",
        "Stopping boundary"
      ),
      col = c(
        curve_cols,
        "black"
      ),
      lty = c(1, 2, 0),
      pch = c(NA, NA, 16),
      lwd = c(2.5, 2.5, 0),
      cex = 0.95,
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
  "figures/case_2_geometric_original.pdf",
  width = 7,
  height = 5
)

plot_case_2_geometric(
  with_extension = figure_data_actual_g$with_extension,
  without_extension = figure_data_actual_g$without_extension,
  ylim = c(0, 4200),
  show_y_label = TRUE,
  show_legend = TRUE
)

dev.off()


# ------------------------------------------------------------
# Higher strike prices
# ------------------------------------------------------------

pdf(
  "figures/case_2_geometric_higher_strikes.pdf",
  width = 7,
  height = 5
)

plot_case_2_geometric(
  with_extension = figure_data_displaced_g$with_extension,
  without_extension = figure_data_displaced_g$without_extension,
  ylim = c(0, 13500),
  show_y_label = FALSE,
  show_legend = FALSE
)

dev.off()


# ============================================================
# Boundary diagnostic at extension dates (USD/JPY=110)
# ============================================================

boundary_summary_g <- function(figure_data) {

  result <- figure_data$with_extension
  indices <- vapply(
    case_2_input$extension_times,
    function(t) which.min(abs(result$time_grid - t)),
    integer(1)
  )

  data.frame(
    time = case_2_input$extension_times,
    exercise_boundary = result$exercise_boundary[indices],
    stop_boundary = result$stop_boundary[indices]
  )
}

cat("\nExercise/stopping boundaries - Original strikes (USD/JPY=110)\n")
print(boundary_summary_g(figure_data_actual_g), row.names = FALSE)

cat("\nExercise/stopping boundaries - Higher strikes (USD/JPY=110)\n")
print(boundary_summary_g(figure_data_displaced_g), row.names = FALSE)

cat("\nCase 2 GMR finished. Plots saved in figures/ and tables in tables/.\n")



# # ============================================================
# # Check exercise, continuation and stopping regions
# # ============================================================

# check_case_2_regions <- function(
#   result,
#   extension_times = c(5, 6, 7),
#   X_max = 16000
# ) {

#   for (t in extension_times) {

#     # ========================================================
#     # Locate extension date
#     # ========================================================

#     i <- which.min(
#       abs(result$time_grid - t)
#     )

#     stopifnot(
#       abs(result$time_grid[i] - t) < 1e-9
#     )


#     # ========================================================
#     # Extract values
#     # ========================================================

#     X <- result$X

#     E <- result$exercise_matrix[i, ]

#     C <- result$continuation_matrix[i, ]

#     V <- result$value_matrix[i, ]


#     # ========================================================
#     # Determine optimal decision at every grid point
#     # ========================================================

#     decision <- rep(
#       "Continue",
#       length(X)
#     )

#     # Terminate the charter without purchasing
#     decision[C < 0 & E < 0] <- "Terminate"

#     # Purchase the ship
#     decision[E > pmax(C, 0)] <- "Purchase"


#     # ========================================================
#     # Check consistency with FD results
#     # ========================================================

#     value_error <- max(
#       abs(V - pmax(E, C, 0))
#     )

#     exercise_mismatch <- sum(
#       (decision == "Purchase") !=
#         result$exercise_indicator[i, ]
#     )

#     # Recalculate the stopping boundary
#     stop_nodes <- which(
#       decision == "Terminate"
#     )

#     calculated_stop <- if (length(stop_nodes)) {
#       max(X[stop_nodes])
#     } else {
#       NA_real_
#     }


#     # ========================================================
#     # Print numerical checks
#     # ========================================================

#     cat("\n============================================\n")
#     cat("Extension date t =", t, "\n")
#     cat("============================================\n")

#     cat("Maximum value error:", value_error, "\n")

#     cat("Exercise indicator mismatches:",
#         exercise_mismatch, "\n")

#     cat("Calculated stopping boundary:",
#         calculated_stop, "\n")

#     cat("Stored stopping boundary:",
#         result$stop_boundary[i], "\n")

#     cat("Stored purchase boundary:",
#         result$exercise_boundary[i], "\n")


#     # ========================================================
#     # Display optimal decision regions
#     # ========================================================

#     selected <- which(
#       X <= X_max
#     )

#     decisions_selected <- decision[selected]

#     regions <- rle(decisions_selected)

#     end_indices <- cumsum(
#       regions$lengths
#     )

#     start_indices <- c(
#       1,
#       head(end_indices, -1) + 1
#     )

#     region_table <- data.frame(
#       Decision = regions$values,
#       X_from = round(X[selected[start_indices]], 0),
#       X_to = round(X[selected[end_indices]], 0)
#     )

#     cat("\nOptimal decision regions (USD/day):\n")

#     print(
#       region_table,
#       row.names = FALSE
#     )

#   }

# }


# # ============================================================
# # Original strikes
# # ============================================================

# cat("\nORIGINAL STRIKES\n")

# check_case_2_regions(
#   result = figure_data_actual_g$with_extension
# )


# # ============================================================
# # Higher strike prices
# # ============================================================

# cat("\nHIGHER STRIKES\n")

# check_case_2_regions(
#   result = figure_data_displaced_g$with_extension
# )
