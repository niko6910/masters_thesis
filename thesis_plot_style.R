# ============================================================
# Shared plot style for all thesis figures (base R graphics)
#
# Source this file once, before any plotting function:
#   source("thesis_plot_style.R")
#
# Contents:
#   - colour palette (from the colour guideline)
#   - figure size and font
#   - thesis_pdf():        open a cairo_pdf device, draw, close
#   - thesis_plot_frame(): empty plot with axes, grid and labels
#   - thesis_legend():     legend in the common style
#   - thesis_number():     tick labels with thousands separator
#                          and a proper minus sign
# ============================================================


# ------------------------------------------------------------
# Colours
# ------------------------------------------------------------

thesis_col <- c(
  navy      = "#002855",
  gard_blue = "#59c1e1",
  jade      = "#00a087",
  orange    = "#ff9b14",
  maroon    = "#cd2d50",
  sky_blue  = "#8dc7e9",
  purple    = "#6e558c"
)

# Default order for categorical series (checked for colour
# blindness; Gard blue and orange have the same lightness, so
# give them different line types when both appear)
thesis_series <- unname(
  thesis_col[c("navy", "gard_blue", "jade", "orange", "maroon")]
)

thesis_ink  <- "#32323c"   # Charcoal: text, axes, tick marks
thesis_grid <- "#dcdcdc"   # Light grey: grid lines
thesis_ref  <- "#8c8c94"   # Reference lines (zero line, t = 3, ...)
thesis_muted <- "#6b6b75"  # Tick labels and axis titles


# ------------------------------------------------------------
# Size and font
# ------------------------------------------------------------

# Width of the text block in inches (16 cm). The figures are
# included with \includegraphics[width=\textwidth]{...}, so a
# 11 pt font in R is 11 pt on the printed page.
thesis_width  <- 6.3
thesis_height <- 3.3

thesis_pointsize <- 11

# Latin Modern = the LaTeX default font. It must be installed
# as a system font (it comes with most TeX distributions, but
# on Windows/macOS it may need to be installed separately:
# https://www.gust.org.pl/projects/e-foundry/latin-modern).
# If it is not available, use "serif" instead.
thesis_font <- "Latin Modern Roman"

thesis_lwd <- 2

# Text size of tick labels, axis titles and legends, relative
# to thesis_pointsize (1.15 * 11 pt = about 12.5 pt)
thesis_axis_cex <- 1.15

# Space reserved to the right of every plot for the legend
# or the line labels (inches).
thesis_legend_width <- 1.5


# ------------------------------------------------------------
# Number formatting for tick labels
# ------------------------------------------------------------

thesis_number <- function(x) {

  out <- format(
    x,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )

  # Typographic minus sign instead of a hyphen, but only on the
  # cairo device; the standard pdf() device cannot draw it
  if (isTRUE(getOption("thesis.unicode", FALSE))) {
    out <- sub("^-", "\u2212", out)
  }

  out
}


# ------------------------------------------------------------
# Open a pdf device, draw the plot and close the device
# ------------------------------------------------------------

thesis_pdf <- function(
  file,
  plot_fun,
  width = thesis_width,
  height = thesis_height
) {

  dir.create(
    dirname(file),
    showWarnings = FALSE,
    recursive = TRUE
  )

  device <- thesis_open_device(file, width, height)

  on.exit({
    grDevices::dev.off()
    options(thesis.unicode = NULL)
  })

  plot_fun()

  invisible(file)
}


# ------------------------------------------------------------
# Open the best available pdf device
# ------------------------------------------------------------
#
# 1. macOS: the native Quartz device. It uses the fonts
#    installed on the Mac and needs no extra software.
# 2. Otherwise cairo_pdf(), if it can actually be loaded.
# 3. Fallback: the standard pdf() device with Times.

thesis_open_device <- function(file, width, height) {

  # ---- 1. Quartz (macOS) -----------------------------------
  if (Sys.info()[["sysname"]] == "Darwin" &&
      isTRUE(capabilities("aqua"))) {

    grDevices::quartz(
      type = "pdf",
      file = file,
      width = width,
      height = height,
      pointsize = thesis_pointsize,
      family = thesis_font
    )

    options(thesis.unicode = TRUE)
    return(invisible("quartz"))
  }

  # ---- 2. Cairo --------------------------------------------
  cairo_ok <- isTRUE(capabilities("cairo")) && tryCatch({
    grDevices::cairo_pdf(
      filename = file,
      width = width,
      height = height,
      pointsize = thesis_pointsize,
      family = thesis_font
    )
    TRUE
  }, warning = function(w) FALSE, error = function(e) FALSE)

  if (cairo_ok) {
    options(thesis.unicode = TRUE)
    return(invisible("cairo"))
  }

  # ---- 3. Standard pdf device ------------------------------
  warning(
    "Neither Quartz nor Cairo is available; using pdf() with Times.",
    call. = FALSE
  )

  grDevices::pdf(
    file = file,
    width = width,
    height = height,
    pointsize = thesis_pointsize,
    family = "Times",
    useDingbats = FALSE
  )

  options(thesis.unicode = FALSE)
  invisible("pdf")
}


# Run this once if a figure fails, and send me the output
thesis_check_setup <- function() {
  cat("R version:      ", R.version.string, "\n")
  cat("OS:             ", Sys.info()[["sysname"]], "\n")
  cat("quartz (aqua):  ", isTRUE(capabilities("aqua")), "\n")
  cat("cairo listed:   ", isTRUE(capabilities("cairo")), "\n")
  cat("systemfonts:    ", requireNamespace("systemfonts", quietly = TRUE), "\n")
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    fams <- unique(systemfonts::system_fonts()$family)
    cat("Latin Modern:   ", paste(grep("Latin Modern|LM Roman", fams, value = TRUE), collapse = ", "), "\n")
  }
}


# ------------------------------------------------------------
# Empty plot with grid, tick labels, axis labels and title
# ------------------------------------------------------------
#
# Minimal style: no box and no axis lines, only light
# horizontal grid lines and a darker line at zero.
# Sets par() for the current device; the curves are drawn
# afterwards with lines(), points(), ...

thesis_plot_frame <- function(
  xlim,
  ylim,
  x_ticks,
  y_ticks,
  xlab,
  ylab,
  title = NULL,
  x_labels = thesis_number(x_ticks),
  y_labels = thesis_number(y_ticks),
  zero_line = FALSE,
  legend_below = FALSE,
  right_space = thesis_legend_width
) {

  # Room for the y tick labels, which vary in width
  y_label_line <- (0.55 * max(nchar(y_labels)) + 1.0) * thesis_axis_cex

  # layout() and mfrow shrink all text when there are 3 or more
  # rows (par("cex") = 0.66). Reset this first, on its own: the
  # margins below are given in text lines, which depend on cex.
  par(cex = 1)

  par(
    mar = c(
      if (legend_below) 5.0 else 3.4,
      y_label_line + 1.3,
      if (is.null(title)) 0.8 else 2.0,
      2.2                                # room for the last x label
    ),
    mgp = c(2.0, 0.5, 0),
    tcl = 0,
    las = 1,
    col = thesis_ink,
    col.axis = thesis_muted,
    col.lab = thesis_muted,
    fg = thesis_ink,
    cex.axis = thesis_axis_cex,
    lend = "round",
    ljoin = "round"
  )

  # Fixed space (inches) on the right for a legend, so that the
  # plot area has the same width with and without a legend and
  # stacked panels line up
  mai <- par("mai")
  mai[4] <- right_space
  par(mai = mai)

  plot.new()
  plot.window(
    xlim = xlim,
    ylim = ylim,
    xaxs = "i",
    yaxs = "i"
  )

  # Grid lines at every tick, both directions
  abline(
    h = y_ticks,
    v = x_ticks,
    col = thesis_grid,
    lwd = 1
  )

  if (zero_line && ylim[1] < 0 && ylim[2] > 0) {
    abline(
      h = 0,
      col = thesis_ref,
      lwd = 1.3
    )
  }

  axis(1, at = x_ticks, labels = x_labels, lwd = 0,
       lwd.ticks = 1.5, tcl = -0.3, col.ticks = thesis_ink)
  axis(2, at = y_ticks, labels = y_labels, lwd = 0,
       lwd.ticks = 1.5, tcl = -0.3, col.ticks = thesis_ink)

  # Axis lines on the left and at the bottom
  box(bty = "l", lwd = 1.5, col = thesis_ink)

  mtext(xlab, side = 1, line = 2.2, col = thesis_muted, cex = thesis_axis_cex)
  mtext(ylab, side = 2, line = y_label_line, las = 0, col = thesis_muted,
        cex = thesis_axis_cex)

  # Title left-aligned with the plot area
  if (!is.null(title)) {
    mtext(title, side = 3, line = 0.7, adj = 0, font = 2, col = thesis_ink)
  }

  invisible(NULL)
}


# ------------------------------------------------------------
# Legends
# ------------------------------------------------------------

# Legend inside the plot area
thesis_legend <- function(
  position,
  legend,
  col,
  lty = 1,
  lwd = thesis_lwd,
  pch = NA,
  ...
) {

  legend(
    position,
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    pch = pch,
    seg.len = 1.6,
    bty = "o",
    bg = "white",
    box.col = NA,
    inset = c(0.015, 0.03),
    text.col = thesis_ink,
    y.intersp = 1.15,
    ...
  )
}

# Legend in one row below the x-axis label.
# Requires legend_below = TRUE in thesis_plot_frame().
thesis_legend_below <- function(
  legend,
  col,
  lty = 1,
  lwd = thesis_lwd,
  pch = NA,
  ...
) {

  usr <- par("usr")

  # 3.3 text lines below the bottom of the plot area
  bottom_in <- grconvertY(usr[3], "user", "inches")
  y_top <- grconvertY(bottom_in - 3.3 * par("csi"), "inches", "user")

  legend(
    x = mean(usr[1:2]),
    y = y_top,
    xjust = 0.5,
    yjust = 1,
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    pch = pch,
    horiz = TRUE,
    bty = "n",
    seg.len = 1.6,
    x.intersp = 0.6,
    text.width = NA,
    text.col = thesis_ink,
    xpd = NA,
    ...
  )
}

# Legend in one row, centred in its own (empty) plot region,
# e.g. a strip between two stacked panels made with layout()
thesis_legend_strip <- function(
  legend,
  col,
  lty = 1,
  lwd = thesis_lwd,
  pch = NA,
  left_in = 0,
  right_in = 0,
  ncol = length(legend),
  ...
) {

  # Same left/right margins as the panels, so the legend is
  # centred under the plot areas and not the whole figure
  par(mai = c(0, left_in, 0, right_in), cex = 1)
  plot.new()

  legend(
    "center",
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    pch = pch,
    ncol = ncol,
    bty = "n",
    seg.len = 2,
    x.intersp = 0.6,
    y.intersp = 1.3,
    text.width = NA,
    text.col = thesis_ink,
    xpd = NA,
    ...
  )
}


# Legend in one row where each label has a short bar in the
# line colour underneath it. Drawn in its own (empty) plot
# region, e.g. a strip between two stacked panels. If the labels
# do not fit, the text is made slightly smaller.
thesis_legend_bars <- function(
  legend,
  col,
  left_in = 0,
  right_in = 0,
  gap_in = 0.25,
  bar_lwd = 3
) {

  par(cex = 1)
  par(mai = c(0, left_in, 0, right_in))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")

  width_in <- par("pin")[1]

  # Equal slots for the entries; each label centred in its slot
  n <- length(legend)
  slot_in <- width_in / n

  cex <- thesis_axis_cex
  repeat {
    w <- strwidth(legend, units = "inches", cex = cex)
    if (max(w) <= slot_in - gap_in || cex <= 0.85) break
    cex <- cex - 0.05
  }

  w_u <- w / width_in
  centre <- (seq_len(n) - 0.5) / n
  x_left <- centre - w_u / 2

  text(
    x = centre,
    y = 0.62,
    labels = legend,
    col = thesis_ink,
    cex = cex,
    xpd = NA
  )

  segments(
    x0 = x_left,
    x1 = x_left + w_u,
    y0 = 0.3,
    col = col,
    lwd = bar_lwd,
    lend = "butt",
    xpd = NA
  )

  invisible(NULL)
}


# Legend to the right of the plot area, top-aligned with it.
# The space for it is reserved by thesis_plot_frame().
thesis_legend_right <- function(
  legend,
  col,
  lty = 1,
  lwd = thesis_lwd,
  pch = NA,
  ...
) {

  usr <- par("usr")

  # Start 0.15 inches to the right of the plot area
  x_left <- grconvertX(
    grconvertX(usr[2], "user", "inches") + 0.15,
    "inches", "user"
  )

  legend(
    x = x_left,
    y = usr[4],
    xjust = 0,
    yjust = 1,
    legend = legend,
    col = col,
    lty = lty,
    lwd = lwd,
    pch = pch,
    bty = "n",
    seg.len = 1.6,
    x.intersp = 0.7,
    y.intersp = 1.4,
    text.col = thesis_ink,
    xpd = NA,
    ...
  )
}

# Labels at the right-hand end of the lines, in the colour of
# each line, instead of a legend. Labels that would overlap are
# pushed apart vertically, and a thin connector is drawn from
# the end of the line to a label that has been moved.
#
# y_end:  the value of each curve at the right edge of the plot
# labels: character vector or expression vector
thesis_end_labels <- function(
  y_end,
  labels,
  col,
  gap_lines = 1.15
) {

  usr <- par("usr")

  # Keep labels inside the vertical range of the plot
  y_line <- pmin(pmax(y_end, usr[3]), usr[4])

  # Minimum vertical distance between labels (user units)
  min_dist <- gap_lines * par("cxy")[2]

  # Push overlapping labels apart, keeping them in the plot range
  ord <- order(y_line)
  y_lab <- y_line[ord]

  for (iter in 1:200) {
    moved <- FALSE
    for (k in seq_along(y_lab)[-1]) {
      overlap <- min_dist - (y_lab[k] - y_lab[k - 1])
      if (overlap > 1e-9) {
        y_lab[k - 1] <- y_lab[k - 1] - overlap / 2
        y_lab[k]     <- y_lab[k]     + overlap / 2
        moved <- TRUE
      }
    }
    y_lab <- pmin(pmax(y_lab, usr[3] + min_dist / 2), usr[4] - min_dist / 2)
    if (!moved) break
  }

  y_label <- numeric(length(y_line))
  y_label[ord] <- y_lab

  # Horizontal positions in inches -> user units
  x_edge_in <- grconvertX(usr[2], "user", "inches")
  x_text <- grconvertX(x_edge_in + 0.12, "inches", "user")
  x_kink <- grconvertX(x_edge_in + 0.06, "inches", "user")

  for (k in seq_along(y_line)) {

    if (abs(y_label[k] - y_line[k]) > 1e-9) {
      segments(
        x0 = c(usr[2], x_kink),
        y0 = c(y_line[k], y_line[k]),
        x1 = c(x_kink, x_text - (x_text - x_kink) * 0.3),
        y1 = c(y_line[k], y_label[k]),
        col = col[k],
        lwd = 0.8,
        xpd = NA
      )
    }

    text(
      x = x_text,
      y = y_label[k],
      labels = labels[k],
      col = col[k],
      adj = c(0, 0.5),
      font = 2,
      xpd = NA
    )
  }

  invisible(y_label)
}


# Extra figure height needed for a legend below the plot, so the
# plot area has the same size with and without the legend
thesis_legend_height <- 2.0 * thesis_pointsize / 72 * 1.2


# ------------------------------------------------------------
# Small helper: label "<text> t = <value>" with italic t,
# matching the LaTeX text
# ------------------------------------------------------------

label_t <- function(text, value) {
  bquote(.(text) ~ italic(t) == .(value))
}
