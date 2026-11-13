# ============================================================
# European T/C contract with purchase option (T/C-POP)
# Geometric mean reversion, Crank--Nicolson in Y = log(X)
#
# Source ship_value_cn_geometric_original_notation.R first.
# For ship_terminal_method = "integrate", also source
# geometric_functions.R (which defines ship_value_g_func).
#
# The return values distinguish:
#   option_value_at_spot: standalone European purchase option
#   tc_value_at_spot:     remaining charter cash flows
#   value_at_spot:        T/C-POP = option + charter cash flows
#
# The two PDEs use the SAME numerical grid and matrix.
# For the option:  gamma = 0; terminal payoff = (ship - K)^+.
# For the charter: gamma = 360*(exp(Y) - fixed_tc_rate);
#                  terminal value = 0.
# ============================================================

finite_difference_tc_pop_g_european <- function(
    tc_rate_func,
    strike_func,
    table_input,
    model_par,
    I = 1800L,
    J = 1000L,
    I_ship = 1800L,
    n_sd = 6,
    X_min_override = NULL,
    X_max_override = NULL,
    ship_terminal_method = c("CN", "integrate"),
    store_surface = FALSE
) {

  ship_terminal_method <- match.arg(ship_terminal_method)

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The 'Matrix' package is required.")
  }
  if (!is.function(tc_rate_func) || !is.function(strike_func)) {
    stop("tc_rate_func and strike_func must be functions of time.")
  }

  I <- as.integer(I)
  J <- as.integer(J)
  I_ship <- as.integer(I_ship)
  if (anyNA(c(I, J, I_ship)) || I < 1L || J < 3L || I_ship < 1L) {
    stop("Choose I >= 1, I_ship >= 1, and J >= 3.")
  }

  # These are ABSOLUTE dates, as in the original T/C-POP code.
  time_0 <- table_input$time
  maturity <- table_input$maturity
  scrap_time <- table_input$remaining_ship_life
  spot_0 <- table_input$spot_rate_0

  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat
  r <- model_par$r
  alpha <- if (is.null(model_par$alpha)) 0.5 else model_par$alpha
  days_in_year <- 360

  checks <- c(time_0, maturity, scrap_time, spot_0,
              kappa, theta, sigma, r, alpha, n_sd)
  if (length(checks) != 10L || any(!is.finite(checks)) ||
      time_0 < 0 || maturity <= time_0 || scrap_time <= maturity ||
      spot_0 <= 0 || kappa <= 0 || sigma <= 0 || r < 0 ||
      alpha < 0 || alpha > 1 || n_sd <= 0) {
    stop("Invalid contract dates, spot rate, or model parameters.")
  }

  # ==========================================================
  # Spatial grid in Y = log(X)
  # Same domain rule as ship_value_cn_g().
  # ==========================================================

  sd_y_inf <- sigma / sqrt(2 * kappa)
  y_min <- min(theta - n_sd * sd_y_inf,
               log(spot_0) - 2 * sd_y_inf)
  y_max <- max(theta + n_sd * sd_y_inf,
               log(spot_0) + 2 * sd_y_inf)

  # Overrides are provided in USD/day, not logarithms.
  if (!is.null(X_min_override)) {
    if (length(X_min_override) != 1L || !is.finite(X_min_override) ||
        X_min_override <= 0) stop("Invalid X_min_override.")
    y_min <- log(X_min_override)
  }
  if (!is.null(X_max_override)) {
    if (length(X_max_override) != 1L || !is.finite(X_max_override) ||
        X_max_override <= 0) stop("Invalid X_max_override.")
    y_max <- log(X_max_override)
  }
  if (!(y_min < log(spot_0) && log(spot_0) < y_max)) {
    stop("Initial freight rate must lie strictly inside the grid.")
  }

  Y <- seq(y_min, y_max, length.out = J + 1L)
  X <- exp(Y)
  y_step <- (y_max - y_min) / J
  n <- J + 1L
  interior <- 2:J
  t_step <- (maturity - time_0) / I
  time_grid <- seq(time_0, maturity, length.out = I + 1L)

  # ==========================================================
  # Terminal ship values at option maturity T
  # Option and ship grids are aligned exactly in log-space.
  # We only need the ship's value at T for a EUROPEAN option.
  # ==========================================================

  ship_result <- NULL

  if (ship_terminal_method == "CN") {
    if (!exists("ship_value_cn_g", mode = "function")) {
      stop("Source 'ship_value_cn_geometric_original_notation.R' first.")
    }

    # Solve the ship PDE only from T to scrap_time.
    ship_result <- ship_value_cn_g(
      model_par = model_par,
      scrap_time = scrap_time,
      time = maturity,
      I = I_ship,
      J = J,
      X_eval = spot_0,
      X_min_override = exp(y_min),
      X_max_override = exp(y_max),
      store_surface = FALSE
    )

    # Use the exact grid returned by the ship solver.
    Y <- ship_result$Y
    X <- ship_result$X
    y_step <- ship_result$y_step
    ship_values_T <- ship_result$value_at_time

  } else {
    if (!exists("ship_value_g_func", mode = "function")) {
      stop("Source 'geometric_functions.R' first for integrate mode.")
    }

    ship_values_T <- ship_value_g_func(
      X = X,
      time = maturity,
      scrap_time = scrap_time,
      model_par = model_par
    )
  }

  strike_T <- strike_func(maturity)
  if (length(strike_T) != 1L || !is.finite(strike_T)) {
    stop("strike_func(maturity) must return one finite number.")
  }

  terminal_payoff <- pmax(ship_values_T - strike_T, 0)

  # Option only: at maturity the ship can be bought or not bought.
  option_next <- terminal_payoff

  # Remaining T/C contract: no payments after option maturity.
  tc_next <- numeric(n)

  if (isTRUE(store_surface)) {
    option_value_matrix <- matrix(NA_real_, nrow = I + 1L, ncol = n)
    tc_value_matrix <- matrix(NA_real_, nrow = I + 1L, ncol = n)
    option_value_matrix[I + 1L, ] <- option_next
    tc_value_matrix[I + 1L, ] <- tc_next
  } else {
    option_value_matrix <- NULL
    tc_value_matrix <- NULL
  }

  # ==========================================================
  # Crank--Nicolson coefficients: same a_j, b_j, c_j and
  # boundary beta's as the original finite_difference_tc_pop.
  # ==========================================================

  drift_interior <- kappa * (theta - Y[interior])
  sigma_sq_half <- sigma^2 / 2

  a_interior <- alpha * (
    -drift_interior / (2 * y_step) + sigma^2 / (2 * y_step^2)
  )
  b_interior <- rep(
    -1 / t_step - alpha * (sigma^2 / y_step^2 + r),
    length(interior)
  )
  c_interior <- alpha * (
    drift_interior / (2 * y_step) + sigma^2 / (2 * y_step^2)
  )

  drift_lower <- kappa * (theta - Y[1L])
  drift_upper <- kappa * (theta - Y[n])

  beta_lower <- c(
    alpha * (-3 * drift_lower / (2 * y_step) +
               sigma^2 / (2 * y_step^2) - r) - 1 / t_step,
    alpha * (4 * drift_lower / (2 * y_step) - sigma^2 / y_step^2),
    alpha * (-drift_lower / (2 * y_step) + sigma^2 / (2 * y_step^2))
  )

  beta_upper <- c(
    alpha * (drift_upper / (2 * y_step) + sigma^2 / (2 * y_step^2)),
    alpha * (-4 * drift_upper / (2 * y_step) - sigma^2 / y_step^2),
    alpha * (3 * drift_upper / (2 * y_step) +
               sigma^2 / (2 * y_step^2) - r) - 1 / t_step
  )

  # Sparse matrix A, assembled and factorized once.
  row_index <- c(rep(interior, each = 3L), rep(1L, 3L), rep(n, 3L))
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

  inv_t_step <- 1 / t_step
  inv_2y_step <- 1 / (2 * y_step)
  inv_y_step_sq <- 1 / y_step^2

  # Create d_vector as in the arithmetic OU implementation.
  # This is used twice per step: gamma=0 for the purchase option,
  # and gamma=360*(X - contracted rate) for the charter.
  make_d_vector <- function(V_next, gamma) {
    first_derivative_next <- (
      V_next[interior + 1L] - V_next[interior - 1L]
    ) * inv_2y_step
    second_derivative_next <- (
      V_next[interior + 1L] - 2 * V_next[interior] +
        V_next[interior - 1L]
    ) * inv_y_step_sq

    d_vector <- numeric(n)
    d_vector[interior] <- (
      -alpha * gamma[interior] -
        V_next[interior] * inv_t_step -
        (1 - alpha) * (
          drift_interior * first_derivative_next +
            sigma_sq_half * second_derivative_next -
            r * V_next[interior] + gamma[interior]
        )
    )

    lower_first_derivative_next <- (
      -3 * V_next[1L] + 4 * V_next[2L] - V_next[3L]
    ) * inv_2y_step
    lower_second_derivative_next <- (
      V_next[1L] - 2 * V_next[2L] + V_next[3L]
    ) * inv_y_step_sq
    d_vector[1L] <- (
      -alpha * gamma[1L] - V_next[1L] * inv_t_step -
        (1 - alpha) * (
          drift_lower * lower_first_derivative_next +
            sigma_sq_half * lower_second_derivative_next -
            r * V_next[1L] + gamma[1L]
        )
    )

    upper_first_derivative_next <- (
      V_next[n - 2L] - 4 * V_next[n - 1L] + 3 * V_next[n]
    ) * inv_2y_step
    upper_second_derivative_next <- (
      V_next[n - 2L] - 2 * V_next[n - 1L] + V_next[n]
    ) * inv_y_step_sq
    d_vector[n] <- (
      -alpha * gamma[n] - V_next[n] * inv_t_step -
        (1 - alpha) * (
          drift_upper * upper_first_derivative_next +
            sigma_sq_half * upper_second_derivative_next -
            r * V_next[n] + gamma[n]
        )
    )
    d_vector
  }

  # ==========================================================
  # Backward induction from option maturity to valuation date
  # ==========================================================

  gamma_zero <- numeric(n)

  for (i in I:1L) {
    # Midpoint contractual rate matches the original implementation
    # and avoids evaluating piecewise rates at jump times.
    tc_mid <- tc_rate_func((time_grid[i] + time_grid[i + 1L]) / 2)
    if (length(tc_mid) != 1L || !is.finite(tc_mid)) {
      stop("tc_rate_func must return one finite rate per time.")
    }
    gamma_tc <- days_in_year * (X - tc_mid)

    # Same coefficient matrix for both claims.
    rhs <- cbind(
      make_d_vector(option_next, gamma_zero),
      make_d_vector(tc_next, gamma_tc)
    )
    current <- as.matrix(Matrix::solve(A_factor, rhs))

    option_next <- current[, 1L]
    tc_next <- current[, 2L]

    if (isTRUE(store_surface)) {
      option_value_matrix[i, ] <- option_next
      tc_value_matrix[i, ] <- tc_next
    }
  }

  # ==========================================================
  # Interpolation at X(time_0), performed in log-space
  # ==========================================================

  y_0 <- log(spot_0)
  option_at_spot <- stats::approx(Y, option_next, xout = y_0)$y
  tc_at_spot <- stats::approx(Y, tc_next, xout = y_0)$y

  list(
    value_at_spot = option_at_spot + tc_at_spot,
    option_value_at_spot = option_at_spot,
    tc_value_at_spot = tc_at_spot,
    X = X,
    Y = Y,
    time_grid = time_grid,
    option_value_matrix = option_value_matrix,
    tc_value_matrix = tc_value_matrix,
    value_matrix = if (isTRUE(store_surface))
      option_value_matrix + tc_value_matrix else NULL,
    ship_values_at_maturity = ship_values_T,
    terminal_payoff = terminal_payoff,
    strike_at_mat = strike_T,
    ship_terminal_method = ship_terminal_method,
    ship_result = ship_result,
    x_min = min(X),
    x_max = max(X),
    y_step = y_step,
    t_step = t_step,
    I = I,
    J = J,
    I_ship = if (ship_terminal_method == "CN") I_ship else NULL
  )
}
