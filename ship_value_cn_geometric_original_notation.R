# ============================================================
# Ship value under geometric mean reversion
# Crank--Nicolson in the logarithmic freight rate Y = log(X)
#
# This version uses the SAME a_j, b_j, c_j, beta_lower,
# beta_upper, and d_vector notation as the original T/C-POP
# finite-difference implementation.
#
# Ship valuation PDE:
#   S_t + kappa_g*(theta_g_star-y)*S_y
#       + 0.5*sigma_g^2*S_yy - r*S + 360*exp(y) = 0
# Terminal condition:
#   S(y, scrap_time) = scrap_value
#
# The calculated S(y,t) is the ship's value in USD, not its log.
# ============================================================

ship_value_cn_g <- function(
    model_par,
    scrap_time,
    time = 0,
    I = 1800L,
    J = 1000L,
    X_eval = NULL,
    X_min_override = NULL,
    X_max_override = NULL,
    n_sd = 6,
    store_surface = TRUE
) {

  # ----------------------------------------------------------
  # General settings and checks
  # ----------------------------------------------------------

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The 'Matrix' package is required.")
  }

  I <- as.integer(I)
  J <- as.integer(J)

  if (length(I) != 1L || length(J) != 1L ||
      is.na(I) || is.na(J) || I < 1L || J < 3L) {
    stop("Choose I >= 1 and J >= 3.")
  }

  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat
  r <- model_par$r
  scrap_value <- model_par$scrap_value
  alpha <- if (is.null(model_par$alpha)) 0.5 else model_par$alpha
  days_in_year <- 360

  parameters <- c(kappa, theta, sigma, r, scrap_value,
                  alpha, time, scrap_time, n_sd)
  if (length(parameters) != 9L || any(!is.finite(parameters)) ||
      kappa <= 0 || sigma <= 0 || r < 0 || scrap_value < 0 ||
      alpha < 0 || alpha > 1 || n_sd <= 0 || scrap_time <= time) {
    stop("Invalid model parameters or time interval.")
  }

  if (!is.null(X_eval) &&
      (length(X_eval) == 0L || any(!is.finite(X_eval)) ||
       any(X_eval <= 0))) {
    stop("X_eval must contain strictly positive, finite freight rates.")
  }

  # ==========================================================
  # Logarithmic freight-rate boundaries
  # ==========================================================

  sd_y_inf <- sigma / sqrt(2 * kappa)
  y_min <- theta - n_sd * sd_y_inf
  y_max <- theta + n_sd * sd_y_inf

  # Ensure evaluation points are comfortably inside the grid.
  if (!is.null(X_eval)) {
    y_min <- min(y_min, min(log(X_eval)) - 2 * sd_y_inf)
    y_max <- max(y_max, max(log(X_eval)) + 2 * sd_y_inf)
  }

  # Bound overrides are supplied as actual freight rates (USD/day).
  if (!is.null(X_min_override)) {
    if (length(X_min_override) != 1L ||
        !is.finite(X_min_override) || X_min_override <= 0) {
      stop("X_min_override must be a positive finite number.")
    }
    y_min <- log(X_min_override)
  }
  if (!is.null(X_max_override)) {
    if (length(X_max_override) != 1L ||
        !is.finite(X_max_override) || X_max_override <= 0) {
      stop("X_max_override must be a positive finite number.")
    }
    y_max <- log(X_max_override)
  }

  if (y_min >= y_max) {
    stop("The lower numerical boundary must be below the upper one.")
  }
  if (!is.null(X_eval) &&
      (any(log(X_eval) <= y_min) || any(log(X_eval) >= y_max))) {
    stop("All evaluation points must lie strictly within the grid.")
  }

  # ==========================================================
  # Step lengths and grids
  # ==========================================================

  t_step <- (scrap_time - time) / I
  y_step <- (y_max - y_min) / J

  time_grid <- seq(time, scrap_time, length.out = I + 1L)
  Y <- y_min + (0:J) * y_step
  X <- exp(Y)                    # Actual freight rates for cash flows

  n <- J + 1L
  interior <- 2:J
  Y_interior <- Y[interior]

  # ==========================================================
  # Terminal condition: ship is worth its scrap value
  # ==========================================================

  V_next <- rep(scrap_value, n)

  if (isTRUE(store_surface)) {
    value_matrix <- matrix(NA_real_, nrow = I + 1L, ncol = n)
    value_matrix[I + 1L, ] <- V_next
  } else {
    value_matrix <- NULL
  }

  # ==========================================================
  # Time-independent finite-difference coefficients
  #
  # Same notation as in finite_difference_tc_pop():
  #
  #     A * V_i = d_vector
  #
  # with a_j, b_j, c_j already containing alpha and 1/t_step.
  # The spatial variable is Y, rather than X.
  # ==========================================================

  drift_interior <- kappa * (theta - Y_interior)
  sigma_sq_half <- sigma^2 / 2

  a_interior <- alpha * (
    -drift_interior / (2 * y_step) +
      sigma^2 / (2 * y_step^2)
  )

  b_interior <- rep(
    -(1 / t_step) - alpha * (sigma^2 / y_step^2 + r),
    length(interior)
  )

  c_interior <- alpha * (
    drift_interior / (2 * y_step) +
      sigma^2 / (2 * y_step^2)
  )

  # ----------------------------------------------------------
  # Lower boundary: same one-sided derivatives as original code
  # ----------------------------------------------------------

  drift_lower <- kappa * (theta - Y[1])

  beta_lower <- numeric(3)
  beta_lower[1] <- alpha * (
    -3 * drift_lower / (2 * y_step) +
      sigma^2 / (2 * y_step^2) - r
  ) - 1 / t_step

  beta_lower[2] <- alpha * (
    4 * drift_lower / (2 * y_step) -
      sigma^2 / y_step^2
  )

  beta_lower[3] <- alpha * (
    -drift_lower / (2 * y_step) +
      sigma^2 / (2 * y_step^2)
  )

  # ----------------------------------------------------------
  # Upper boundary: corrected one-sided derivative signs
  # ----------------------------------------------------------

  drift_upper <- kappa * (theta - Y[n])

  beta_upper <- numeric(3)
  beta_upper[1] <- alpha * (
    drift_upper / (2 * y_step) +
      sigma^2 / (2 * y_step^2)
  )

  beta_upper[2] <- alpha * (
    -4 * drift_upper / (2 * y_step) -
      sigma^2 / y_step^2
  )

  beta_upper[3] <- alpha * (
    3 * drift_upper / (2 * y_step) +
      sigma^2 / (2 * y_step^2) - r
  ) - 1 / t_step

  # ==========================================================
  # Build sparse coefficient matrix A and factorize it once
  # ==========================================================

  row_index <- c(
    rep(interior, each = 3L),
    rep(1L, 3L),
    rep(n, 3L)
  )

  column_index <- c(
    as.vector(rbind(interior - 1L, interior, interior + 1L)),
    1:3,
    (n - 2L):n
  )

  coefficient_values <- c(
    as.vector(rbind(a_interior, b_interior, c_interior)),
    beta_lower,
    beta_upper
  )

  A <- Matrix::sparseMatrix(
    i = row_index,
    j = column_index,
    x = coefficient_values,
    dims = c(n, n)
  )

  A_factor <- Matrix::lu(A)

  # ==========================================================
  # Quantities precomputed for backward induction
  # ==========================================================

  inv_t_step <- 1 / t_step
  inv_2y_step <- 1 / (2 * y_step)
  inv_y_step_sq <- 1 / y_step^2

  # Annual earnings from operating the ship: Gamma(y) = 360*e^y
  gamma <- days_in_year * X

  # ==========================================================
  # Backward induction
  # ==========================================================

  for (i in I:1L) {

    # --------------------------------------------------------
    # Right-hand side d_vector, interior nodes
    # --------------------------------------------------------

    first_derivative_next <- (
      V_next[interior + 1L] - V_next[interior - 1L]
    ) * inv_2y_step

    second_derivative_next <- (
      V_next[interior + 1L] -
        2 * V_next[interior] +
        V_next[interior - 1L]
    ) * inv_y_step_sq

    d_vector <- numeric(n)
    d_vector[interior] <- (
      -alpha * gamma[interior] -
        V_next[interior] * inv_t_step -
        (1 - alpha) * (
          drift_interior * first_derivative_next +
            sigma_sq_half * second_derivative_next -
            r * V_next[interior] +
            gamma[interior]
        )
    )

    # --------------------------------------------------------
    # Right-hand side, lower boundary
    # --------------------------------------------------------

    lower_first_derivative_next <- (
      -3 * V_next[1] + 4 * V_next[2] - V_next[3]
    ) * inv_2y_step

    lower_second_derivative_next <- (
      V_next[1] - 2 * V_next[2] + V_next[3]
    ) * inv_y_step_sq

    d_vector[1] <- (
      -alpha * gamma[1] -
        V_next[1] * inv_t_step -
        (1 - alpha) * (
          drift_lower * lower_first_derivative_next +
            sigma_sq_half * lower_second_derivative_next -
            r * V_next[1] +
            gamma[1]
        )
    )

    # --------------------------------------------------------
    # Right-hand side, upper boundary
    # --------------------------------------------------------

    upper_first_derivative_next <- (
      V_next[n - 2L] - 4 * V_next[n - 1L] + 3 * V_next[n]
    ) * inv_2y_step

    upper_second_derivative_next <- (
      V_next[n - 2L] - 2 * V_next[n - 1L] + V_next[n]
    ) * inv_y_step_sq

    d_vector[n] <- (
      -alpha * gamma[n] -
        V_next[n] * inv_t_step -
        (1 - alpha) * (
          drift_upper * upper_first_derivative_next +
            sigma_sq_half * upper_second_derivative_next -
            r * V_next[n] +
            gamma[n]
        )
    )

    # --------------------------------------------------------
    # Solve A * V_i = d_vector
    # --------------------------------------------------------

    V_current <- as.numeric(Matrix::solve(A_factor, d_vector))

    if (isTRUE(store_surface)) {
      value_matrix[i, ] <- V_current
    }

    V_next <- V_current
  }

  # ==========================================================
  # Interpolate at requested spot freight rates (using Y)
  # ==========================================================

  value_at_time <- V_next

  value_at_spot <- if (is.null(X_eval)) {
    NULL
  } else {
    stats::approx(x = Y, y = value_at_time, xout = log(X_eval))$y
  }

  # ==========================================================
  # Return results (ship values are in USD)
  # ==========================================================

  list(
    X = X,
    Y = Y,
    time_grid = time_grid,
    value_matrix = value_matrix,
    value_at_time = value_at_time,
    value_at_spot = value_at_spot,
    X_eval = X_eval,
    x_min = X[1],
    x_max = X[n],
    y_min = y_min,
    y_max = y_max,
    y_step = y_step,
    t_step = t_step,
    I = I,
    J = J,
    alpha = alpha
  )
}
