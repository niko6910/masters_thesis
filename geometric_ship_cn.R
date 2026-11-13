# ============================================================
# Ship valuation under geometric mean reversion
# Crank-Nicolson finite-difference method
# ============================================================

# ============================================================
# Helper 1: Determine logarithmic freight-rate bounds
# ============================================================

.geometric_grid_bounds <- function(
  model_par,
  spot_rates,
  horizon,
  tail_prob = 2.5e-6,
  X_min_override = NULL,
  X_max_override = NULL
) {

  # ----------------------------------------------------------
  # Check inputs
  # ----------------------------------------------------------

  if (
    any(!is.finite(spot_rates)) ||
    any(spot_rates <= 0) ||
    length(horizon) != 1L ||
    !is.finite(horizon) || horizon <= 0 ||
    length(tail_prob) != 1L ||
    !is.finite(tail_prob) ||
    tail_prob <= 0 || tail_prob >= 0.5
  ) {
    stop("Invalid spot rates, horizon or tail probability.")
  }

  # ----------------------------------------------------------
  # Conditional moments of Y(t+s)
  # ----------------------------------------------------------

  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat

  elapsed <- seq(0, horizon, length.out = 201L)

  exp_kappa <- exp(-kappa * elapsed)

  sd_Y <- sigma * sqrt(
    (1 - exp(-2 * kappa * elapsed)) / (2 * kappa)
  )

  z_value <- qnorm(1 - tail_prob)

  # Evaluate each initial freight rate, since the function also
  # supports a vector of rates when creating Table 3.
  lower_bounds <- numeric(length(spot_rates))
  upper_bounds <- numeric(length(spot_rates))

  for (i in seq_along(spot_rates)) {

    mean_Y <- theta +
      (log(spot_rates[i]) - theta) * exp_kappa

    lower_bounds[i] <- min(mean_Y - z_value * sd_Y)
    upper_bounds[i] <- max(mean_Y + z_value * sd_Y)
  }

  y_min <- min(lower_bounds)
  y_max <- max(upper_bounds)

  # ----------------------------------------------------------
  # Optional freight-rate bounds supplied by the user
  # ----------------------------------------------------------

  if (!is.null(X_min_override)) {

    if (
      length(X_min_override) != 1L ||
      !is.finite(X_min_override) || X_min_override <= 0
    ) {
      stop("X_min_override must be positive and finite.")
    }

    y_min <- log(X_min_override)
  }

  if (!is.null(X_max_override)) {

    if (
      length(X_max_override) != 1L ||
      !is.finite(X_max_override) || X_max_override <= 0
    ) {
      stop("X_max_override must be positive and finite.")
    }

    y_max <- log(X_max_override)
  }

  if (
    !is.finite(y_min) || !is.finite(y_max) ||
    y_min >= y_max ||
    any(log(spot_rates) <= y_min) ||
    any(log(spot_rates) >= y_max)
  ) {
    stop("The numerical bounds must contain all spot rates.")
  }

  c(y_min = y_min, y_max = y_max)
}


# ============================================================
# Helper 2: Finite-difference coefficients and sparse matrices
# ============================================================

.geometric_cn_matrices <- function(Y, t_step, model_par) {

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("The 'Matrix' package is required.")
  }

  if (length(Y) < 4L || !is.finite(t_step) || t_step <= 0) {
    stop("Invalid state grid or time step.")
  }

  # ----------------------------------------------------------
  # Grid and model parameters
  # ----------------------------------------------------------

  J <- length(Y) - 1L
  n <- J + 1L
  interior <- 2:J

  Y_step <- Y[2] - Y[1]

  kappa <- model_par$kappa_hat
  theta <- model_par$theta_hat_star
  sigma <- model_par$sigma_hat
  r <- model_par$r

  alpha <- if (is.null(model_par$alpha)) {
    0.5
  } else {
    model_par$alpha
  }

  if (!is.finite(alpha) || alpha < 0 || alpha > 1) {
    stop("alpha must lie between 0 and 1.")
  }

  # ----------------------------------------------------------
  # Time-independent drift at each grid point
  # ----------------------------------------------------------

  drift <- kappa * (theta - Y)
  drift_interior <- drift[interior]

  sigma_sq_half <- sigma^2 / 2

  # ----------------------------------------------------------
  # Interior coefficients: a_j, b_j, c_j
  # ----------------------------------------------------------

  a_interior <- (
    -drift_interior / (2 * Y_step) +
      sigma_sq_half / Y_step^2
  )

  b_interior <- rep(
    -2 * sigma_sq_half / Y_step^2 - r,
    length(interior)
  )

  c_interior <- (
    drift_interior / (2 * Y_step) +
      sigma_sq_half / Y_step^2
  )

  # ----------------------------------------------------------
  # Lower boundary: one-sided first and second differences
  # ----------------------------------------------------------

  drift_lower <- drift[1]

  beta_lower <- numeric(3)

  beta_lower[1] <- (
    -3 * drift_lower / (2 * Y_step) +
      sigma_sq_half / Y_step^2 - r
  )

  beta_lower[2] <- (
    4 * drift_lower / (2 * Y_step) -
      2 * sigma_sq_half / Y_step^2
  )

  beta_lower[3] <- (
    -drift_lower / (2 * Y_step) +
      sigma_sq_half / Y_step^2
  )

  # ----------------------------------------------------------
  # Upper boundary: one-sided first and second differences
  # ----------------------------------------------------------

  drift_upper <- drift[n]

  beta_upper <- numeric(3)

  beta_upper[1] <- (
    drift_upper / (2 * Y_step) +
      sigma_sq_half / Y_step^2
  )

  beta_upper[2] <- (
    -4 * drift_upper / (2 * Y_step) -
      2 * sigma_sq_half / Y_step^2
  )

  beta_upper[3] <- (
    3 * drift_upper / (2 * Y_step) +
      sigma_sq_half / Y_step^2 - r
  )

  # ----------------------------------------------------------
  # Assemble the sparse spatial operator G
  # ----------------------------------------------------------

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

  G <- Matrix::sparseMatrix(
    i = row_index,
    j = column_index,
    x = coefficient_values,
    dims = c(n, n)
  )

  # ----------------------------------------------------------
  # Construct A and B; factorize A only once
  # ----------------------------------------------------------

  identity <- Matrix::Diagonal(n)

  A <- identity - alpha * t_step * G
  B <- identity + (1 - alpha) * t_step * G

  A_factor <- Matrix::lu(A)

  list(
    A = A,
    B = B,
    A_factor = A_factor,
    G = G,
    Y_step = Y_step,
    t_step = t_step
  )
}


# ============================================================
# Helper 3: Solve one backward finite-difference time step
# ============================================================

.geometric_cn_step <- function(V_next, gamma, cn) {

  # ----------------------------------------------------------
  # Construct the right-hand-side vector
  # ----------------------------------------------------------

  d_vector <- (
    cn$B %*% V_next +
      cn$t_step * gamma
  )

  # ----------------------------------------------------------
  # Solve A * V_current = d_vector
  # ----------------------------------------------------------

  V_current <- Matrix::solve(
    cn$A_factor,
    d_vector
  )

  if (is.matrix(V_next)) {
    return(as.matrix(V_current))
  }

  as.numeric(V_current)
}


# ============================================================
# Ship value function: geometric mean reversion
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
  tail_prob = 2.5e-6,
  store_surface = FALSE
) {

  # ----------------------------------------------------------
  # General settings and input checks
  # ----------------------------------------------------------

  I <- as.integer(I)
  J <- as.integer(J)

  parameters <- c(
    model_par$kappa_hat,
    model_par$theta_hat_star,
    model_par$sigma_hat,
    model_par$r,
    model_par$scrap_value,
    time,
    scrap_time
  )

  if (
    length(parameters) != 7L ||
    any(!is.finite(parameters)) ||
    model_par$kappa_hat <= 0 ||
    model_par$sigma_hat <= 0 ||
    model_par$r < 0 ||
    model_par$scrap_value < 0 ||
    length(I) != 1L || is.na(I) || I < 1L ||
    length(J) != 1L || is.na(J) || J < 3L ||
    time > scrap_time
  ) {
    stop("Invalid ship-model parameters or grid.")
  }

  # For a standalone ship valuation, this is the default
  # evaluation point. It is also used to define grid bounds.
  eval_spots <- if (is.null(X_eval)) {
    exp(model_par$theta_hat_star)
  } else {
    X_eval
  }

  # ----------------------------------------------------------
  # Special case: the ship has reached its scrap date
  # ----------------------------------------------------------

  if (scrap_time == time) {

    return(list(
      X = eval_spots,
      Y = log(eval_spots),
      time_grid = time,
      value_matrix = NULL,
      value_at_time = rep(model_par$scrap_value, length(eval_spots)),
      value_at_spot = if (is.null(X_eval)) NULL else
        rep(model_par$scrap_value, length(X_eval))
    ))
  }

  # ==========================================================
  # Finite-difference freight-rate bounds
  # ==========================================================

  bounds <- .geometric_grid_bounds(
    model_par = model_par,
    spot_rates = eval_spots,
    horizon = scrap_time - time,
    tail_prob = tail_prob,
    X_min_override = X_min_override,
    X_max_override = X_max_override
  )

  y_min <- bounds[1]
  y_max <- bounds[2]

  # ==========================================================
  # Step lengths and grids
  # ==========================================================

  t_step <- (scrap_time - time) / I
  Y_step <- (y_max - y_min) / J

  time_grid <- seq(
    time,
    scrap_time,
    length.out = I + 1L
  )

  # Uniform grid in log freight rates.
  Y <- y_min + (0:J) * Y_step

  # Actual freight rates used when evaluating cash flows.
  X <- exp(Y)

  # ==========================================================
  # Matrix initialization and terminal condition
  # ==========================================================

  # At the end of the economic life, the ship is worth scrap.
  V_next <- rep(
    model_par$scrap_value,
    J + 1L
  )

  value_matrix <- if (isTRUE(store_surface)) {
    matrix(NA_real_, nrow = I + 1L, ncol = J + 1L)
  } else {
    NULL
  }

  if (isTRUE(store_surface)) {
    value_matrix[I + 1L, ] <- V_next
  }

  # ==========================================================
  # Time-independent finite-difference coefficients
  # ==========================================================

  cn <- .geometric_cn_matrices(
    Y = Y,
    t_step = t_step,
    model_par = model_par
  )

  # Earnings are daily freight rates multiplied by 360 days.
  # This source term is present throughout the ship's life.
  gamma_ship <- 360 * X

  # ==========================================================
  # Backward induction: scrap_time --> time
  # ==========================================================

  for (i in I:1L) {

    # --------------------------------------------------------
    # Calculate the new ship-value vector at time_grid[i]
    # --------------------------------------------------------

    V_current <- .geometric_cn_step(
      V_next = V_next,
      gamma = gamma_ship,
      cn = cn
    )

    # --------------------------------------------------------
    # Store results if the entire value surface was requested
    # --------------------------------------------------------

    if (isTRUE(store_surface)) {
      value_matrix[i, ] <- V_current
    }

    # The current solution becomes the next known vector.
    V_next <- V_current
  }

  # ==========================================================
  # Interpolate ship values at requested spot freight rates
  # ==========================================================

  value_at_time <- V_next

  value_at_spot <- if (is.null(X_eval)) {
    NULL
  } else {
    stats::approx(
      x = Y,
      y = value_at_time,
      xout = log(X_eval)
    )$y
  }

  # ==========================================================
  # Return results
  # ==========================================================

  list(
    X = X,
    Y = Y,
    time_grid = time_grid,
    value_matrix = value_matrix,
    value_at_time = value_at_time,
    value_at_spot = value_at_spot,
    X_eval = X_eval,
    x_min = min(X),
    x_max = max(X),
    y_min = min(Y),
    y_max = max(Y),
    Y_step = cn$Y_step,
    t_step = cn$t_step,
    I = I,
    J = J
  )
}


# ============================================================
# Table 3: Ship values by current freight rate and ship life
# ============================================================

make_table_3_g <- function(
  model_par,
  table_input,
  I = 1800L,
  J = 1000L,
  tail_prob = 2.5e-6,
  X_min_override = NULL,
  X_max_override = NULL
) {

  spot_rates <- table_input$spot_rate_0
  remaining_lives <- table_input$remaining_ship_life

  out <- matrix(
    NA_real_,
    nrow = length(spot_rates),
    ncol = length(remaining_lives)
  )

  for (j in seq_along(remaining_lives)) {

    ship_maturity <- table_input$time + remaining_lives[j]

    ship_result <- ship_value_cn_g(
      model_par = model_par,
      scrap_time = ship_maturity,
      time = table_input$time,
      I = I,
      J = J,
      X_eval = spot_rates,
      tail_prob = tail_prob,
      X_min_override = X_min_override,
      X_max_override = X_max_override,
      store_surface = FALSE
    )

    out[, j] <- ship_result$value_at_spot / 1e6
  }

  rownames(out) <- spot_rates
  colnames(out) <- remaining_lives

  out
}
