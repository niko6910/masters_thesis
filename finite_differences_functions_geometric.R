# ============================================================
# Optimized Finite Difference Method for geometric T/C-POPs
# Counterpart to finite_differences_functions_optimized.R
# ============================================================
# The same Y grid is used for ship and contract. Ship values
# are calculated using CN, NEVER quadrature/integrate().
# The ship PDE is rolled back from scrap to option maturity and
# then alongside the contract PDE to time 0.

source("geometric_ship_cn.R")

# ------------------------------------------------------------
# Strike and fixed-rate helpers (same as arithmetic OU)
# ------------------------------------------------------------
make_linear_strike_func <- function(strike_at_0, strike_at_mat, maturity) {
  function(t) strike_at_0 - (strike_at_0 - strike_at_mat) * (t / maturity)
}
make_constant_tc_rate_func <- function(fixed_rate) {
  function(t) fixed_rate
}

# ============================================================
# American / Bermudan / European T/C-POP
# ============================================================
finite_difference_tc_pop_g <- function(
    tc_rate_func,
    strike_func = NULL,
    table_input,
    model_par,
    option_type = c("American", "Bermudan", "European"),
    I = 1800L,
    J = 1000L,
    I_ship = 1800L,
    tail_prob = 2.5e-6,
    X_min_override = NULL,
    X_max_override = NULL,
    include_tc_cashflows = TRUE,
    store_ship_surface = FALSE) {

  option_type <- match.arg(option_type)
  I <- as.integer(I)
  J <- as.integer(J)
  I_ship <- as.integer(I_ship)
  if (I < 1L || J < 3L || I_ship < 1L) stop("Require I, I_ship >= 1 and J >= 3.")
  if (!is.function(tc_rate_func)) stop("tc_rate_func must be a function.")
  if (!is.logical(include_tc_cashflows) || length(include_tc_cashflows) != 1L) {
    stop("include_tc_cashflows must be TRUE or FALSE.")
  }

  time <- table_input$time
  maturity <- table_input$maturity
  scrap_time <- if (!is.null(table_input$scrap_time)) {
    table_input$scrap_time
  } else {
    table_input$remaining_ship_life
  }
  spot_rate_0 <- table_input$spot_rate_0
  par_values <- c(model_par$kappa_hat, model_par$theta_hat_star,
                  model_par$sigma_hat, model_par$r, model_par$scrap_value)
  if (length(par_values) != 5L || any(!is.finite(par_values)) ||
      model_par$kappa_hat <= 0 || model_par$sigma_hat <= 0 ||
      model_par$r < 0 || model_par$scrap_value < 0 ||
      any(!is.finite(c(time, maturity, scrap_time, spot_rate_0))) ||
      length(spot_rate_0) != 1L || spot_rate_0 <= 0 ||
      maturity <= time || scrap_time < maturity) {
    stop("Invalid geometric model parameters or contract dates.")
  }
  time_grid <- seq(time, maturity, length.out = I + 1L)
  t_step <- (maturity - time) / I
  exercise_start_time <- if (is.null(table_input$exercise_start_time)) {
    time
  } else {
    table_input$exercise_start_time
  }
  if (length(exercise_start_time) != 1L || !is.finite(exercise_start_time)) {
    stop("Invalid exercise_start_time.")
  }

  # ----------------------------------------------------------
  # Identify exact exercise/extension grid indices
  # ----------------------------------------------------------
  grid_indices <- function(dates, label) {
    vapply(dates, function(t_ex) {
      idx <- which.min(abs(time_grid - t_ex))
      if (!is.finite(t_ex) || abs(time_grid[idx] - t_ex) > 1e-9) {
        stop(label, " date ", t_ex, " must lie exactly on the time grid.")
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
    if (is.null(exercise_times) || is.null(exercise_strikes) ||
        length(exercise_times) < 1L ||
        length(exercise_times) != length(exercise_strikes) ||
        any(!is.finite(c(exercise_times, exercise_strikes))) ||
        anyDuplicated(exercise_times) ||
        any(exercise_times < time | exercise_times > maturity) ||
        !any(abs(exercise_times - maturity) < 1e-9)) {
      stop("Bermudan exercise dates and strikes must be valid and include maturity.")
    }
    exercise_indices <- grid_indices(exercise_times, "Exercise")
    strike_at_mat <- exercise_strikes[which.min(abs(exercise_times - maturity))]
  } else {
    if (!is.function(strike_func)) stop("Provide strike_func(t).")
    strike_at_mat <- strike_func(maturity)
  }
  if (length(strike_at_mat) != 1L || !is.finite(strike_at_mat)) {
    stop("The final strike must be a finite scalar.")
  }
  extension_times <- if (is.null(table_input$extension_times)) numeric(0) else
    table_input$extension_times
  extension_indices <- grid_indices(extension_times, "Extension")

  # ----------------------------------------------------------
  # Common grid covers the full ship horizon (not only T_option)
  # ----------------------------------------------------------
  bounds <- .geometric_grid_bounds(
    model_par = model_par, spot_rates = spot_rate_0,
    horizon = scrap_time - time, tail_prob = tail_prob,
    X_min_override = X_min_override, X_max_override = X_max_override)
  Y <- seq(bounds[1L], bounds[2L], length.out = J + 1L)
  X <- exp(Y)
  n <- length(X)

  # ----------------------------------------------------------
  # Ship at option maturity, starting at scrap date
  # ----------------------------------------------------------
  if (scrap_time > maturity) {
    ship_result <- ship_value_cn_g(
      model_par = model_par, scrap_time = scrap_time,
      time = maturity, I = I_ship, J = J,
      X_eval = spot_rate_0,
      X_min_override = exp(bounds[1L]),
      X_max_override = exp(bounds[2L]),
      store_surface = store_ship_surface)
    # Use its grid to ensure exact spatial alignment.
    Y <- ship_result$Y
    X <- ship_result$X
    ship_next <- ship_result$value_at_time
  } else {
    ship_result <- NULL
    ship_next <- rep(model_par$scrap_value, n)
  }
  cn <- .geometric_cn_matrices(Y, t_step, model_par)
  gamma_ship <- 360 * X

  # ----------------------------------------------------------
  # Full output matrices, matching the arithmetic OU contract
  # ----------------------------------------------------------
  value_matrix <- matrix(NA_real_, I + 1L, n)
  continuation_matrix <- matrix(NA_real_, I + 1L, n)
  exercise_matrix <- matrix(NA_real_, I + 1L, n)
  exercise_indicator <- matrix(FALSE, I + 1L, n)
  stop_boundary <- rep(NA_real_, I + 1L)
  ship_value_matrix <- if (store_ship_surface) matrix(NA_real_, I + 1L, n) else NULL
  if (store_ship_surface) ship_value_matrix[I + 1L, ] <- ship_next

  terminal_exercise <- ship_next - strike_at_mat
  exercise_matrix[I + 1L, ] <- terminal_exercise
  value_matrix[I + 1L, ] <- pmax(terminal_exercise, 0)
  exercise_indicator[I + 1L, ] <- terminal_exercise > 0

  # ----------------------------------------------------------
  # Backward induction for both claims using the same CN operator
  # ----------------------------------------------------------
  for (i in I:1L) {
    time_i <- time_grid[i]
    time_next <- time_grid[i + 1L]

    # 1) Ship value at time_i for immediate purchase payoff.
    ship_i <- .geometric_cn_step(ship_next, gamma_ship, cn)
    if (store_ship_surface) ship_value_matrix[i, ] <- ship_i

    # 2) Charter continuation value including operating earnings.
    gamma_contract <- if (include_tc_cashflows) {
      tc_mid <- tc_rate_func((time_i + time_next) / 2)
      if (length(tc_mid) != 1L || !is.finite(tc_mid)) {
        stop("tc_rate_func must return one finite daily rate.")
      }
      360 * (X - tc_mid)
    } else {
      rep(0, n)
    }
    C_i <- .geometric_cn_step(value_matrix[i + 1L, ], gamma_contract, cn)
    continuation_matrix[i, ] <- C_i

    # 3) Exercise opportunities.
    purchase_allowed <- switch(option_type,
      American = (time_i >= exercise_start_time - 1e-10),
      Bermudan = (i %in% exercise_indices),
      European = FALSE)
    if (purchase_allowed) {
      strike_i <- if (option_type == "Bermudan") {
        exercise_strikes[match(i, exercise_indices)]
      } else {
        strike_func(time_i)
      }
      if (length(strike_i) != 1L || !is.finite(strike_i)) {
        stop("Strike must be one finite USD amount at each exercise date.")
      }
      exercise_value <- ship_i - strike_i
      exercise_matrix[i, ] <- exercise_value
    } else {
      exercise_value <- rep(-Inf, n)
    }

    # 4) Compare continuation, purchase, and optional free exit.
    exit_allowed <- (i %in% extension_indices)
    if (exit_allowed) {
      value_matrix[i, ] <- pmax(C_i, exercise_value, 0)
      exercise_indicator[i, ] <- purchase_allowed &
        (exercise_value > pmax(C_i, 0))
      nodes <- which(C_i < 0 & exercise_value < 0)
      if (length(nodes)) stop_boundary[i] <- max(X[nodes])
    } else if (purchase_allowed) {
      value_matrix[i, ] <- pmax(C_i, exercise_value)
      exercise_indicator[i, ] <- exercise_value > C_i
    } else {
      value_matrix[i, ] <- C_i
    }
    ship_next <- ship_i
  }

  # ----------------------------------------------------------
  # Exercise boundaries (USD/day) and time-0 interpolation
  # ----------------------------------------------------------
  exercise_boundary <- rep(NA_real_, I + 1L)
  for (i in seq_len(I + 1L)) {
    nodes <- which(exercise_indicator[i, ])
    if (length(nodes)) exercise_boundary[i] <- X[min(nodes)]
  }
  interpolate_y <- function(values) {
    stats::approx(x = Y, y = values, xout = log(spot_rate_0))$y
  }
  list(
    tc_rate = if (include_tc_cashflows)
      vapply(time_grid, tc_rate_func, numeric(1)) else rep(NA_real_, I + 1L),
    X = X, Y = Y, time_grid = time_grid,
    x_min = min(X), x_max = max(X), y_min = min(Y), y_max = max(Y),
    X_step = NULL, Y_step = cn$Y_step, t_step = t_step,
    strike_at_mat = strike_at_mat,
    value_at_spot = interpolate_y(value_matrix[1L, ]),
    ship_value_at_spot = interpolate_y(ship_next),
    value_matrix = value_matrix,
    continuation_matrix = continuation_matrix,
    exercise_matrix = exercise_matrix,
    exercise_indicator = exercise_indicator,
    exercise_boundary = exercise_boundary,
    ship_value_matrix = ship_value_matrix,
    ship_result = if (store_ship_surface) ship_result else NULL,
    option_type = option_type,
    exercise_times = exercise_times, exercise_strikes = exercise_strikes,
    extension_times = extension_times,
    extension_indices = extension_indices, stop_boundary = stop_boundary)
}
