# ============================================================
# Plotting function for Case 1 (used for both OU and GMR)
#
# source("case_1_plot_functions.R") in case_1_loechte.R and
# case_1_geometric.R. Each plot is saved as its own pdf with
# pdf(), as for Case 2.
# ============================================================


# ============================================================
# Contract values and net gains from early exercise
# (Figures 6.1 and 7.3)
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
