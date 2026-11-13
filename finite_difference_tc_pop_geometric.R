# ============================================================
# Crank-Nicolson for T/C contracts with purchase options
# Geometric mean reversion: OU in Y(t) = log(X(t))
#
# dY = kappa_g * (theta_g_star - Y) dt + sigma_g dW^Q
# PDE: U_t + kappa_g(theta_g_star-y) U_y
#            + 0.5*sigma_g^2 U_yy - r*U
#            + 360*(exp(y)-TC(t)) = 0
#
# Supports European, American and Bermudan purchase options.
# Convention: output includes remaining T/C cash flows, as in
# the original Lochte & De Giovanni T/C-POP implementation.
# ============================================================

# If needed, source your existing valuation functions first:
# source("geometric_functions.R")

# ------------------------------------------------------------
# Gauss-Legendre quadrature nodes/weights on [-1, 1]
# Requires only base R (Golub-Welsch construction).
# ------------------------------------------------------------

.gauss_legendre_g <- function(n = 20L) {
  n <- as.integer(n)
  if (n < 2L) stop("n_quadrature must be at least 2.")

  k <- seq_len(n - 1L)
  beta <- k / sqrt(4 * k^2 - 1)
  jacobi <- matrix(0, nrow = n, ncol = n)
  jacobi[cbind(k, k + 1L)] <- beta
  jacobi[cbind(k + 1L, k)] <- beta

  eig <- eigen(jacobi, symmetric = TRUE)
  ord <- order(eig$values)
  list(
    nodes = eig$values[ord],
    weights = 2 * eig$vectors[1L, ord]^2
  )
}

# ------------------------------------------------------------
# Fast ship value for a VECTOR of spot freight rates.
# Integrates the conditional mean of X(t+s) over s in [0,tau].
# Unlike ship_value_g_func(), this avoids an integrate() call
# for every grid node at every American exercise date.
# ------------------------------------------------------------

.ship_value_g_quad <- function(X, time, scrap_time,
                               model_par, quadrature) {
  tau <- scrap_time - time
  if (tau < -1e-10) stop("scrap_time must be >= time.")
  if (any(!is.finite(X)) || any(X <= 0)) {
    stop("All spot freight rates must be positive and finite.")
  }
  if (tau <= 1e-10) return(rep(model_par$scrap_value, length(X)))

  kappa <- model_par$kappa_hat
  sigma <- model_par$sigma_hat
  theta <- model_par$theta_hat_star
  r <- model_par$r

  # Change integration interval from [-1,1] to [0,tau].
  s <- tau * (quadrature$nodes + 1) / 2
  weights <- tau * quadrature$weights / 2
  b <- exp(-kappa * s)
  constant <- -r * s + theta * (1 - b) +
    sigma^2 / (4 * kappa) * (1 - b^2)

  log_X <- log(X)
  flow <- numeric(length(X))
  for (q in seq_along(s)) {
    flow <- flow + weights[q] * exp(constant[q] + b[q] * log_X)
  }

  360 * flow + exp(-r * tau) * model_par$scrap_value
}

# ============================================================
# Finite-difference valuation under geometric mean reversion
# ============================================================

finite_difference_tc_pop_g <- function(
    tc_rate_func,
    strike_func = NULL,
    table_input,
    model_par,
    option_type = c("European", "American", "Bermudan"),
    I = 1800L,
    J = 1000L,
    tail_prob = 2.5e-6,
    X_min_override = NULL,
    X_max_override = NULL,
    n_quadrature = 20L,
    include_tc_cashflows = TRUE
) {
  option_type <- match.arg(option_type)
  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop("Install the 'Matrix' package.")
  }

  # ----------------------------------------------------------
  # Parameters and dates
  # ----------------------------------------------------------

  I <- as.integer(I)
  J <- as.integer(J)
  if (I < 1L || J < 3L) stop("Use I >= 1 and J >= 3.")

  kappa <- model_par$kappa_hat
  sigma <- model_par$sigma_hat
  theta <- model_par$theta_hat_star
  r <- model_par$r
  alpha <- if (is.null(model_par$alpha)) 0.5 else model_par$alpha
  if (length(kappa) != 1L || length(sigma) != 1L ||
      length(theta) != 1L || length(r) != 1L ||
      !is.finite(kappa) || !is.finite(sigma) ||
      !is.finite(theta) || !is.finite(r) ||
      kappa <= 0 || sigma <= 0 || !is.finite(alpha) ||
      alpha < 0 || alpha > 1) {
    stop("Invalid geometric model parameters or alpha.")
  }

  t0 <- table_input$time
  T <- table_input$maturity
  x0 <- table_input$spot_rate_0
  # Preserve the naming used by the original FD function.
  scrap_time <- if (!is.null(table_input$scrap_time)) {
    table_input$scrap_time
  } else {
    table_input$remaining_ship_life
  }
  if (length(t0) != 1L || length(T) != 1L ||
      length(x0) != 1L || length(scrap_time) != 1L ||
      any(!is.finite(c(t0, T, x0, scrap_time))) ||
      x0 <= 0 || T <= t0 || scrap_time < T) {
    stop("Require 0 < spot_rate_0, time < maturity <= scrap_time.")
  }
  if (!is.finite(tail_prob) || tail_prob <= 0 || tail_prob >= 0.5) {
    stop("tail_prob must lie between 0 and 0.5.")
  }

  time_grid <- seq(t0, T, length.out = I + 1L)
  dt <- (T - t0) / I
  t_step <- dt

  # ----------------------------------------------------------
  # Exercise dates and terminal strike
  # ----------------------------------------------------------

  exercise_start_time <- if (is.null(table_input$exercise_start_time)) {
    t0
  } else {
    table_input$exercise_start_time
  }

  find_grid_indices <- function(dates, label) {
    vapply(dates, function(d) {
      idx <- which.min(abs(time_grid - d))
      if (abs(time_grid[idx] - d) > 1e-9) {
        stop(label, " time ", d, " does not coincide with the time grid.")
      }
      idx
    }, integer(1))
  }

  exercise_indices <- integer(0)
  exercise_times <- NULL
  exercise_strikes <- NULL

  if (option_type == "Bermudan") {
    exercise_times <- table_input$exercise_times
    exercise_strikes <- table_input$exercise_strikes
    if (length(exercise_times) == 0L ||
        length(exercise_times) != length(exercise_strikes) ||
        anyDuplicated(exercise_times) ||
        any(exercise_times < t0) ||
        !any(abs(exercise_times - T) < 1e-9)) {
      stop("Supply matching Bermudan exercise_times/strikes, including maturity.")
    }
    exercise_indices <- find_grid_indices(exercise_times, "Exercise")
    strike_at_mat <- exercise_strikes[which.min(abs(exercise_times - T))]
  } else {
    if (!is.function(strike_func)) {
      stop("For European/American options, provide strike_func(t).")
    }
    strike_at_mat <- strike_func(T)
  }
  if (length(strike_at_mat) != 1L || !is.finite(strike_at_mat)) {
    stop("The terminal strike must be one finite number.")
  }

  extension_times <- if (is.null(table_input$extension_times)) {
    numeric(0)
  } else {
    table_input$extension_times
  }
  extension_indices <- find_grid_indices(extension_times, "Extension")

  # ----------------------------------------------------------
  # Y-grid: envelope of conditional NORMAL distributions of Y(t).
  # Use the whole [t0,T] horizon so that log(x0) is in the grid.
  # X_min/X_max overrides refer to actual daily freight rates.
  # ----------------------------------------------------------

  t_check <- seq(0, T - t0, length.out = 101L)
  decay <- exp(-kappa * t_check)
  mean_y <- theta + (log(x0) - theta) * decay
  sd_y <- sigma * sqrt((1 - decay^2) / (2 * kappa))
  z <- qnorm(1 - tail_prob)

  y_min <- min(mean_y - z * sd_y)
  y_max <- max(mean_y + z * sd_y)
  if (!is.null(X_min_override)) {
    if (length(X_min_override) != 1L ||
        !is.finite(X_min_override) || X_min_override <= 0) {
      stop("X_min_override must be positive and finite.")
    }
    y_min <- log(X_min_override)
  }
  if (!is.null(X_max_override)) {
    if (length(X_max_override) != 1L ||
        !is.finite(X_max_override) || X_max_override <= 0) {
      stop("X_max_override must be positive and finite.")
    }
    y_max <- log(X_max_override)
  }
  if (y_min >= log(x0) || y_max <= log(x0) || y_min >= y_max) {
    stop("The numerical bounds must contain the initial freight rate.")
  }

  dy <- (y_max - y_min) / J
  Y <- seq(y_min, y_max, length.out = J + 1L)
  X <- exp(Y)
  n <- length(Y)

  # ----------------------------------------------------------
  # Generator G: kappa*(theta-y)*d/dy + D*d2/dy2 - r.
  # Interior: central differences.
  # Endpoints: same one-sided formulas as the arithmetic OU FD,
  # with the corrected signs at the upper boundary.
  # ----------------------------------------------------------

  D <- 0.5 * sigma^2
  drift <- kappa * (theta - Y)
  interior <- 2:J
  left <- D / dy^2 - drift[interior] / (2 * dy)
  centre <- -2 * D / dy^2 - r
  right <- D / dy^2 + drift[interior] / (2 * dy)

  lower <- c(
    -3 * drift[1] / (2 * dy) + D / dy^2 - r,
     4 * drift[1] / (2 * dy) - 2 * D / dy^2,
    -drift[1] / (2 * dy) + D / dy^2
  )
  upper <- c(
     drift[n] / (2 * dy) + D / dy^2,
    -4 * drift[n] / (2 * dy) - 2 * D / dy^2,
     3 * drift[n] / (2 * dy) + D / dy^2 - r
  )

  G <- Matrix::sparseMatrix(
    i = c(rep(interior, each = 3L), rep(1L, 3L), rep(n, 3L)),
    j = c(as.vector(rbind(interior - 1L, interior,
                          interior + 1L)), 1:3, (n-2L):n),
    x = c(as.vector(rbind(left,
                          rep(centre, length(interior)),
                          right)), lower, upper),
    dims = c(n, n)
  )

  identity <- Matrix::Diagonal(n = n)
  A <- identity - alpha * dt * G
  A_factor <- Matrix::lu(A)

  # ----------------------------------------------------------
  # Terminal condition: max(ship value - strike, 0).
  # Ship value uses fast vectorized quadrature.
  # ----------------------------------------------------------

  quadrature <- .gauss_legendre_g(n_quadrature)
  ship_values <- function(time) {
    .ship_value_g_quad(X, time, scrap_time, model_par, quadrature)
  }

  terminal_exercise <- ship_values(T) - strike_at_mat

  value_matrix <- matrix(NA_real_, I + 1L, n)
  continuation_matrix <- matrix(NA_real_, I + 1L, n)
  exercise_matrix <- matrix(NA_real_, I + 1L, n)
  exercise_indicator <- matrix(FALSE, I + 1L, n)
  stop_boundary <- rep(NA_real_, I + 1L)

  value_matrix[I + 1L, ] <- pmax(terminal_exercise, 0)
  exercise_matrix[I + 1L, ] <- terminal_exercise
  exercise_indicator[I + 1L, ] <- terminal_exercise > 0

  # ----------------------------------------------------------
  # Step backward in time.
  # Midpoint cash flow avoids complications at time-varying TC
  # rate changes; for constant rates it matches ordinary CN.
  # ----------------------------------------------------------

  for (i in seq.int(I, 1L, by = -1L)) {
    time_i <- time_grid[i]
    time_next <- time_grid[i + 1L]
    V_next <- value_matrix[i + 1L, ]

    if (include_tc_cashflows) {
      tc_rate_mid <- tc_rate_func((time_i + time_next) / 2)
      if (length(tc_rate_mid) != 1L || !is.finite(tc_rate_mid)) {
        stop("tc_rate_func must return one finite value.")
      }
      gamma_mid <- 360 * (X - tc_rate_mid)
    } else {
      gamma_mid <- numeric(n)
    }

    rhs <- V_next + (1 - alpha) * dt *
      as.numeric(G %*% V_next) + dt * gamma_mid
    continuation <- as.numeric(Matrix::solve(A_factor, rhs))
    continuation_matrix[i, ] <- continuation

    can_purchase <- FALSE
    if (option_type == "American") {
      can_purchase <- (time_i >= exercise_start_time - 1e-10)
    } else if (option_type == "Bermudan") {
      can_purchase <- (i %in% exercise_indices)
    }

    if (can_purchase) {
      strike_i <- if (option_type == "American") {
        strike_func(time_i)
      } else {
        exercise_strikes[match(i, exercise_indices)]
      }
      immediate <- ship_values(time_i) - strike_i
      exercise_matrix[i, ] <- immediate
    } else {
      immediate <- rep(-Inf, n)
    }

    can_exit <- i %in% extension_indices
    if (can_exit) {
      value_matrix[i, ] <- pmax(continuation, immediate, 0)
      stop_nodes <- which(continuation < 0 & immediate < 0)
      if (length(stop_nodes) > 0L) {
        stop_boundary[i] <- max(X[stop_nodes])
      }
    } else if (can_purchase) {
      value_matrix[i, ] <- pmax(continuation, immediate)
    } else {
      value_matrix[i, ] <- continuation
    }

    if (can_purchase) {
      comparison_value <- if (can_exit) {
        pmax(continuation, 0)
      } else {
        continuation
      }
      exercise_indicator[i, ] <- immediate > comparison_value
    }
  }

  # ----------------------------------------------------------
  # Exercise boundary and value at the requested spot rate.
  # Interpolate in Y, NOT in X (the FD grid is uniform in Y).
  # ----------------------------------------------------------

  exercise_boundary <- rep(NA_real_, I + 1L)
  for (i in seq_len(I + 1L)) {
    nodes <- which(exercise_indicator[i, ])
    if (length(nodes) > 0L) exercise_boundary[i] <- X[min(nodes)]
  }

  value_at_spot <- approx(
    x = Y, y = value_matrix[1L, ],
    xout = log(x0), rule = 1
  )$y

  list(
    X = X,
    Y = Y,
    time_grid = time_grid,
    x_min = min(X),
    x_max = max(X),
    y_min = y_min,
    y_max = y_max,
    X_step = NULL,       # X is NOT equally spaced
    Y_step = dy,
    t_step = t_step,
    strike_at_mat = strike_at_mat,
    value_at_spot = value_at_spot,
    value_matrix = value_matrix,
    continuation_matrix = continuation_matrix,
    exercise_matrix = exercise_matrix,
    exercise_indicator = exercise_indicator,
    exercise_boundary = exercise_boundary,
    stop_boundary = stop_boundary,
    option_type = option_type,
    exercise_times = exercise_times,
    exercise_strikes = exercise_strikes,
    extension_times = extension_times,
    extension_indices = extension_indices,
    tc_rate = if (include_tc_cashflows) {
      vapply(time_grid, tc_rate_func, numeric(1))
    } else {
      rep(NA_real_, length(time_grid))
    }
  )
}
