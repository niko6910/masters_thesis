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
  show_legend = TRUE,
  continuation = c("tint", "stripes", "none"),
  tint_alpha = 0.11,       # opacity of the tint (continuation = "tint")
  stripe_density = 8,      # stripes per inch (continuation = "stripes")
  stripe_alpha = 0.45      # opacity of the stripes
) {

  continuation <- match.arg(continuation)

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
  # Continuation regions, in the colour of each curve
  # ============================================================
  # Each curve shades only the band between itself and the
  # nearest curve below it (or the x-axis), so the bands never
  # overlap. The full continuation region of a rate is still
  # everything below its curve. Drawn before the curves so the
  # curves sit on top.

  if (continuation != "none") {

    # All boundaries on the time grid of the first curve,
    # infinite values clipped to the top, NA kept as NA
    t_grid <- fd_results[[1]]$time_grid

    b_mat <- sapply(fd_results, function(res) {
      b <- res$exercise_boundary
      b[is.infinite(b)] <- ylim[2]
      b <- pmin(pmax(b, ylim[1]), ylim[2])
      if (identical(res$time_grid, t_grid)) b
      else approx(res$time_grid, b, xout = t_grid, rule = 2)$y
    })

    b_mat <- matrix(b_mat, nrow = length(t_grid))

    for (i in seq_along(fd_results)) {

      upper <- b_mat[, i]

      # Highest of the other curves that lies below this one
      lower <- rep(ylim[1], length(t_grid))
      for (j in seq_along(fd_results)[-i]) {
        below <- !is.na(b_mat[, j]) & b_mat[, j] < upper
        lower[below] <- pmax(lower[below], b_mat[below, j])
      }

      keep <- !is.na(upper)
      x <- t_grid[keep]
      poly_x <- c(x, rev(x))
      poly_y <- c(upper[keep], rev(lower[keep]))

      if (continuation == "tint") {

        polygon(
          poly_x, poly_y,
          col = adjustcolor(curve_cols[i], alpha.f = tint_alpha),
          border = NA
        )

      } else {

        polygon(
          poly_x, poly_y,
          density = stripe_density,
          angle = 45,
          col = adjustcolor(curve_cols[i], alpha.f = stripe_alpha),
          border = NA,
          lwd = 0.5
        )

      }

    }

  }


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
