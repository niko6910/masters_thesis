# ============================================================
# Plotting functions for Case 2 (used for both OU and GMR)
#
# Based on plot_case_2_geometric() in case_2_geometric.R, with
# these changes:
#   - no text labels at the stopping boundaries
#   - larger text on the axes, axis titles and legend
#   - no dotted vertical lines below the stopping points, since
#     they ran into the legend once the text was larger
#   - legend position can be chosen (legend_position)
#
# Each plot is saved as its own pdf with pdf(), as before.
# ============================================================


# ============================================================
# Critical freight-rate curves for Case 2
# ============================================================

plot_case_2_boundaries <- function(
  with_extension,
  without_extension,
  ylim = c(0, 4000),
  show_y_label = TRUE,
  show_legend = TRUE,
  legend_position = "bottomleft"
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

  # Larger margins than before, to make room for the larger text
  par(
    mar = if (show_y_label) {
      c(5.0, 6.6, 0.8, 2.0)
    } else {
      c(5.0, 5.4, 0.8, 2.0)
    },
    mgp = c(2.3, 0.8, 0),
    cex.axis = 1.4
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
  # Stopping boundaries at t = 5, 6, 7 (points only, no text)
  # ============================================================

  if (length(stop_times) > 0) {

    points(
      stop_times,
      stop_values,
      pch = 16,
      cex = 1.2,
      col = "black"
    )

  }


  # ============================================================
  # Axis labels
  # ============================================================

  mtext(
    "Time (years)",
    side = 1,
    line = 3.2,
    cex = 1.35
  )

  if (show_y_label) {

    mtext(
      "Critical freight rate (USD/day)",
      side = 2,
      line = 4.8,
      cex = 1.35
    )

  }


  # ============================================================
  # Legend
  # ============================================================

  if (show_legend) {

    legend(
      legend_position,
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
      pt.cex = 1.2,
      cex = 1.25,
      bty = "n",
      inset = 0.02
    )

  }

}


# ============================================================
# Print the boundary values used in the text
# ============================================================
#
# Replaces the numbers that were written in the plots.
# ============================================================

print_case_2_boundaries <- function(
  with_extension,
  without_extension,
  times = c(3, 5, 6, 7, 8)
) {

  idx <- vapply(
    times,
    function(t) which.min(abs(with_extension$time_grid - t)),
    integer(1)
  )

  out <- data.frame(
    time = times,
    purchase_with_extension = round(with_extension$exercise_boundary[idx]),
    purchase_without_extension = round(without_extension$exercise_boundary[idx]),
    stopping_boundary = round(with_extension$stop_boundary[idx])
  )

  print(out, row.names = FALSE)

  invisible(out)

}
