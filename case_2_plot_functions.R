# ============================================================
# Plotting functions for Case 2 (used for both OU and GMR)
#
# source("case_2_plot_functions.R") in case_2_loechte.R and
# case_2_geometric.R. Each plot is saved as its own pdf with
# pdf(), as for Case 1.
# ============================================================


# ============================================================
# Critical freight-rate curves for Case 2
# (same design as the Case 1 plots: title above the plot,
# one-row legend below the x-axis label, colours from the
# colour guideline)
# ============================================================

plot_case_2_boundaries <- function(
  with_extension,
  without_extension,
  ylim = c(0, 7000),
  title = NULL,
  label_stops = FALSE,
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

  # Colours from the colour guideline
  curve_cols <- c(
    "#002855",   # Navy:       with extension options
    "#59C1E1"    # Gard blue:  without extension options
  )

  stop_col <- "#CD2D50"   # Maroon red: stopping boundary

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

  # Bottom margin makes room for the legend below the x-axis
  # label, top margin for the title. The left margin is a bit
  # wider than in Case 1, since the tick labels (e.g. 16,000)
  # are wider.
  par(
    mar = c(
      if (show_legend) 6.6 else 4.2,
      if (show_y_label) 6.0 else 3.3,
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

  # Start of American exercise period
  abline(
    v = 3,
    col = "grey65",
    lty = 2,
    lwd = 1
  )


  # ============================================================
  # Exercise boundaries (both solid, as in Case 1)
  # ============================================================

  # Without extension options (drawn first, so the curve with
  # extension options lies on top where they coincide)
  lines(
    time_grid,
    exercise_without,
    col = curve_cols[2],
    lwd = 2.5,
    lty = 1
  )

  # With extension options
  lines(
    time_grid,
    exercise_with,
    col = curve_cols[1],
    lwd = 2.5,
    lty = 1
  )


  # ============================================================
  # Stopping boundaries at t = 5, 6, 7
  # ============================================================

  if (length(stop_times) > 0) {

    points(
      stop_times,
      stop_values,
      pch = 16,
      cex = 1.3,
      col = stop_col
    )

      if (label_stops) {

      text(
        stop_times,
        stop_values,
        labels = format(round(stop_values), big.mark = ","),
        pos = 1,          # below the point
        offset = 0.7,
        cex = 0.95,
        col = stop_col
      )

    }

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
      line = 4.3,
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

    # Top of the legend 4.1 text lines below the plot area
    y_legend <- grconvertY(
      grconvertY(usr[3], "user", "inches") - 4.1 * par("csi"),
      "inches",
      "user"
    )

    # Centred on the whole figure (not only the plot area)
    legend(
      x = grconvertX(0.5, "ndc", "user"),
      y = y_legend,
      xjust = 0.5,
      yjust = 1,
      legend = c(
        "With extension options  ",
        "Without extension options  ",
        "Stopping boundary  "
      ),
      col = c(curve_cols, stop_col),
      lty = c(1, 1, 0),
      pch = c(NA, NA, 16),
      lwd = c(2.5, 2.5, NA),
      pt.cex = 1.3,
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
