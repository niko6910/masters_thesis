# ============================================================
# Critical freight-rate curves for the American T/C-POP
# (used for both OU and GMR)
#
# source("american_plot_functions.R") in
# run_finite_differences_loechte.R and run_geometric_results.R.
# Same design as the Case 1 and Case 2 plots: title above the
# plot, one-row legend below the x-axis label, colours from the
# colour guideline.
# ============================================================

plot_exercise_boundaries <- function(
  fd_results,
  ylim = c(0, 50000),
  title = NULL,
  show_y_label = TRUE,
  show_legend = TRUE
) {

  # ============================================================
  # Plot settings
  # ============================================================

  # Colours from the colour guideline, one per contracted T/C rate
  curve_cols <- c(
    "#002855",   # Navy
    "#59C1E1",   # Gard blue
    "#00A087",   # Jade green
    "#FF9B14",   # Orange
    "#CD2D50"    # Maroon red
  )

  curve_cols <- rep(
    curve_cols,
    length.out = length(fd_results)
  )

  old_par <- par(no.readonly = TRUE)

  on.exit(par(old_par))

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

  time_range <- range(fd_results[[1]]$time_grid)

  plot(
    NA,
    xlim = time_range,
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

  x_ticks <- seq(time_range[1], time_range[2], by = 1)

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
  # Grid lines (including the ones at the top and right edges)
  # ============================================================

  usr <- par("usr")

  segments(
    x0 = usr[1], x1 = usr[2],
    y0 = y_ticks,
    col = "grey90",
    lwd = 0.5,
    xpd = TRUE
  )

  segments(
    x0 = x_ticks,
    y0 = usr[3], y1 = usr[4],
    col = "grey93",
    lwd = 0.5,
    xpd = TRUE
  )


  # ============================================================
  # Exercise boundary curves
  # ============================================================

  for (i in seq_along(fd_results)) {

    lines(
      fd_results[[i]]$time_grid,
      fd_results[[i]]$exercise_boundary,
      col = curve_cols[i],
      lwd = 2.5,
      lty = 1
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
  # The first entry is a label without a line, so the rates
  # themselves can be short and the row fits the width.

  if (show_legend) {

    y_legend <- grconvertY(
      grconvertY(usr[3], "user", "inches") - 4.1 * par("csi"),
      "inches",
      "user"
    )

    rate_labels <- format(
      as.numeric(names(fd_results)),
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE
    )

    legend(
      x = grconvertX(0.5, "ndc", "user"),
      y = y_legend,
      xjust = 0.5,
      yjust = 1,
      legend = c("T/C rate (USD/day):", rate_labels),
      col = c(NA, curve_cols),
      lty = c(0, rep(1, length(fd_results))),
      lwd = c(NA, rep(2.5, length(fd_results))),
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
