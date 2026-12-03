# ============================================================
# Plots for Case 1 (Bermudan T/C-POP)
#
# Contract values at t = 0 and t = 15 and net gains from early
# exercise at t = 5 and t = 10. The same function is used for
# the OU results (Figure 6.1) and the GMR results (Figure 7.3),
# since both result objects contain X, time_grid, value_matrix,
# exercise_matrix and continuation_matrix.
#
# Requires: source("thesis_plot_style.R")
# ============================================================

plot_case_1 <- function(
  result,
  ylim = c(-20, 70),
  y_by = 10,
  title = NULL,
  show_labels = FALSE,
  right_space = 0.3
) {

  # ============================================================
  # Extract results
  # ============================================================

  X_grid <- result$X

  row_at <- function(t) which.min(abs(result$time_grid - t))

  value_t0  <- result$value_matrix[row_at(0), ] / 1e6
  value_t15 <- result$value_matrix[row_at(15), ] / 1e6

  net_gain <- function(t) {
    (
      result$exercise_matrix[row_at(t), ] -
        result$continuation_matrix[row_at(t), ]
    ) / 1e6
  }

  net_gain_t5  <- net_gain(5)
  net_gain_t10 <- net_gain(10)


  # ============================================================
  # Styles: all solid; colours separate the curves
  # ============================================================

  curves <- list(
    list(y = value_t0,     col = thesis_col[["navy"]],      lty = "solid"),
    list(y = value_t15,    col = thesis_col[["gard_blue"]], lty = "solid"),
    list(y = net_gain_t5,  col = thesis_col[["orange"]],    lty = "solid"),
    list(y = net_gain_t10, col = thesis_col[["maroon"]],    lty = "solid")
  )

  # Labels at the line ends (bold, italic t as in the text)
  bold_t <- function(text, value) {
    bquote(bold(.(text)) ~ bolditalic(t) ~ bold("=") ~ bold(.(value)))
  }

  legend_labels <- as.expression(list(
    label_t("Value at", 0),
    label_t("Value at", 15),
    label_t("Net gain at", 5),
    label_t("Net gain at", 10)
  ))

  end_labels <- as.expression(list(
    bold_t("Value at", 0),
    bold_t("Value at", 15),
    bold_t("Net gain at", 5),
    bold_t("Net gain at", 10)
  ))


  # ============================================================
  # Frame
  # ============================================================

  x_ticks <- seq(0, 40000, by = 10000)
  y_ticks <- seq(ylim[1], ylim[2], by = y_by)

  thesis_plot_frame(
    xlim = c(0, 40000),
    ylim = ylim,
    x_ticks = x_ticks,
    y_ticks = y_ticks,
    xlab = "Freight rate (USD/day)",
    ylab = "Value / net gain (USD millions)",
    title = title,
    zero_line = TRUE,
    legend_below = FALSE,
    right_space = if (show_labels) thesis_legend_width else right_space
  )


  # ============================================================
  # Curves
  # ============================================================

  for (curve in curves) {
    lines(
      X_grid,
      curve$y,
      col = curve$col,
      lty = curve$lty,
      lwd = thesis_lwd
    )
  }


  # ============================================================
  # Labels at the right-hand end of each line
  # ============================================================

  if (show_labels) {

    x_right <- 40000

    y_end <- vapply(
      curves,
      function(curve) approx(X_grid, curve$y, xout = x_right)$y,
      numeric(1)
    )

    thesis_end_labels(
      y_end = y_end,
      labels = end_labels,
      col = vapply(curves, `[[`, character(1), "col")
    )
  }

  invisible(list(
    col = vapply(curves, `[[`, character(1), "col"),
    legend = legend_labels
  ))
}


# ============================================================
# Both strike structures in one figure:
#   (a) panel, legend strip, (b) panel
# ============================================================
#
# Use with thesis_pdf(..., width = case_1_pair_width,
#                     height = case_1_pair_height)

case_1_pair_width  <- 6.3
case_1_pair_height <- 7.6

plot_case_1_pair <- function(
  result_original,
  result_higher,
  ylim_original = c(-20, 50),
  ylim_higher = c(-10, 20),
  title_original = "(a) Original strike prices",
  title_higher = "(b) Higher strike prices"
) {

  # Rows: panel (a), legend strip, panel (b)
  layout(
    matrix(1:3, ncol = 1),
    heights = c(1, 0.25, 1)
  )

  style <- plot_case_1(
    result_original,
    ylim = ylim_original,
    y_by = 10,
    title = title_original
  )

  # Remember the left/right margins of the panel, so the legend
  # is centred under the plot area
  mai <- par("mai")

  thesis_legend_bars(
    legend = style$legend,
    col = style$col,
    # Use the full figure width, so the larger text fits
    left_in = 0.1,
    right_in = 0.1
  )

  plot_case_1(
    result_higher,
    ylim = ylim_higher,
    y_by = 5,
    title = title_higher
  )

  invisible(NULL)
}
