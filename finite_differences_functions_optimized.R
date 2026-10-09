# ============================================================
# Optimized Finite Difference Method for American T/C-POP
# Løchte & De Giovanni
#
# This version is mathematically equivalent to the original
# implementation, but avoids repeatedly constructing and solving
# a large dense matrix.
#
# Main changes:
#   1. The freight-rate grid is created vectorially.
#   2. Coefficients that do not depend on time are calculated once.
#   3. The finite-difference matrix is stored as a sparse matrix.
#   4. The sparse matrix is factorized once and reused at every
#      backward time step.
#   5. Interior right-hand-side calculations are vectorized.
#   6. Terminal and early-exercise calculations are vectorized.
#
# The full output matrices are still retained so that the existing
# diagnostics and plots in run_finite_differences_loechte.R can be
# used without changing their structure.
# ============================================================

source("loechte_functions.R")


# ============================================================
# Helper functions: linear strike and constant T/C rate
# ============================================================

make_linear_strike_func <- function(
  strike_at_0,
  strike_at_mat,
  maturity
) {

  function(t) {

    strike_at_0 -
      (strike_at_0 - strike_at_mat) *
      (t / maturity)

  }

}


make_constant_tc_rate_func <- function(
  fixed_rate
) {

  function(t) {
    fixed_rate
  }

}


# ============================================================
# Finite difference function
# ============================================================

finite_difference_tc_pop <- function(
  tc_rate_func,
  strike_func = NULL,
  table_input,
  model_par,
  option_type = c("American", "Bermudan"),
  I = 1800L,
  J = 10000L,
  tail_prob = 0.0000025,
  X_min_override = NULL,
  X_max_override = NULL,
  use_loechte_C3 = FALSE
) {

  option_type <- match.arg(option_type)

  # ----------------------------------------------------------
  # Check package
  # ----------------------------------------------------------
  #
  # Matrix lets us store only the non-zero elements of the
  # finite-difference system. This is important because the
  # coefficient matrix is almost completely empty.
  # ----------------------------------------------------------

  if (!requireNamespace("Matrix", quietly = TRUE)) {
    stop(
      "The 'Matrix' package is required for the optimized ",
      "finite-difference implementation."
    )
  }


  # ----------------------------------------------------------
  # General settings
  # ----------------------------------------------------------

  days_in_year <- 360

  if (is.null(table_input$exercise_start_time)) {

      exercise_start_time <- 0

    } else {

      exercise_start_time <- table_input$exercise_start_time

    }

  # ----------------------------------------------------------
  # Strike at maturity
  # ----------------------------------------------------------

  if (option_type == "American") {
    
    strike_at_mat <- strike_func(
      table_input$maturity
    )

  } else if (option_type == "Bermudan") {

    # Check that Bermudan exercise information exists

    if (
      is.null(table_input$exercise_times) ||
        is.null(table_input$exercise_strikes)
    ) {
      stop(
        "For Bermudan options, table_input must contain ",
        "exercise_times and exercise_strikes."
      )
    }

    # Check that dates and strikes have same length

    if (
      length(table_input$exercise_times) !=
        length(table_input$exercise_strikes)
    ) {
      stop(
        "exercise_times and exercise_strikes must have ",
        "the same length."
      )
    }

    # Final exercise date must equal maturity

    if (
      max(table_input$exercise_times) !=
        table_input$maturity
    ) {
      stop(
        "For a Bermudan option, the final exercise date ",
        "must equal maturity."
      )
    }

    # Strike used at maturity

    strike_at_mat <- table_input$exercise_strikes[
      table_input$exercise_times ==
        table_input$maturity
    ]

  }


  # ==========================================================
  # Finite-difference freight-rate bounds
  # ==========================================================

  # Conditional mean of X(T) given X(0)

  time_to_maturity <- (
    table_input$maturity -
      table_input$time
  )

  exp_kappa_T <- exp(
    -model_par$kappa *
      time_to_maturity
  )

  mean_X_T <- (
    table_input$spot_rate_0 *
      exp_kappa_T +
      model_par$theta_star *
      (
        1 -
          exp_kappa_T
      )
  )


  # # ==========================================================
  # # Finite-difference freight-rate bounds (Constant spot rate)
  # # ==========================================================

  # spot_rate_0_constant <- model_par$theta_star

  # # Conditional mean of X(T) given X(0)

  # time_to_maturity <- (
  #   table_input$maturity -
  #     table_input$time
  # )

  # exp_kappa_T <- exp(
  #   -model_par$kappa *
  #     time_to_maturity
  # )

  # mean_X_T <- (
  #   spot_rate_0_constant *
  #     exp_kappa_T +
  #     model_par$theta_star *
  #     (
  #       1 -
  #         exp_kappa_T
  #     )
  # )


  # Conditional standard deviation of X(T) given X(0)

  sd_X_T <- (
    model_par$sigma *
      sqrt(
        (
          1 -
            exp(
              -2 *
                model_par$kappa *
                time_to_maturity
            )
        ) /
          (2 * model_par$kappa)
      )
  )


  # Lower and upper grid boundaries

  # x_min <- qnorm(
  #   tail_prob,
  #   mean = mean_X_T,
  #   sd = sd_X_T
  # )

  # x_max <- qnorm(
  #   1 - tail_prob,
  #   mean = mean_X_T,
  #   sd = sd_X_T
  # )

  # ============================================================
# Freight-rate boundaries
# ============================================================

if (is.null(X_min_override)) {

  x_min <- qnorm(
    tail_prob,
    mean = mean_X_T,
    sd = sd_X_T
  )

} else {

  x_min <- X_min_override

}


if (is.null(X_max_override)) {

  x_max <- qnorm(
    1 - tail_prob,
    mean = mean_X_T,
    sd = sd_X_T
  )

} else {

  x_max <- X_max_override

}


  # ==========================================================
  # Step lengths and grids
  # ==========================================================

  t_step <- table_input$maturity / I

  X_step <- (
    x_max -
      x_min
  ) / J


  # Time grid

  time_grid <- seq(
    0,
    table_input$maturity,
    length.out = I + 1
  )


  # ==========================================================
  # Bermudan exercise dates on the finite-difference grid
  # ==========================================================

  if (option_type == "Bermudan") {

    exercise_indices <- vapply(
      table_input$exercise_times,
      function(t_ex) {

        idx <- which.min(
          abs(time_grid - t_ex)
        )

        # Require the Bermudan date to lie exactly on the grid

        if (
          abs(
            time_grid[idx] - t_ex
          ) > 1e-10
        ) {
          stop(
            paste0(
              "Exercise time ",
              t_ex,
              " does not lie exactly on the time grid. ",
              "Choose I so that all exercise dates are grid points."
            )
          )
        }

        idx

      },
      integer(1)
    )

  }

  # ==========================================================
  # Extension dates
  # ==========================================================

  if (is.null(table_input$extension_times)) {

    extension_times <- numeric(0)
    extension_indices <- integer(0)

  } else {

    extension_times <- table_input$extension_times

    extension_indices <- vapply(
      extension_times,
      function(t_ex) {

        idx <- which.min(
          abs(time_grid - t_ex)
        )

        if (
          abs(time_grid[idx] - t_ex) > 1e-10
        ) {
          stop(
            paste0(
              "Extension time ",
              t_ex,
              " does not lie exactly on the time grid. ",
              "Choose I so that all extension dates are grid points."
            )
          )
        }

        idx
      },
      integer(1)
    )

  }

  # ----------------------------------------------------------
  # CHANGE 1:
  # Create the freight-rate grid directly instead of filling it
  # one element at a time in an R loop.
  # ----------------------------------------------------------

  X <- x_min + (0:J) * X_step


  # ==========================================================
  # Matrix initialization
  # ==========================================================

  value_matrix <- matrix(
    NA_real_,
    nrow = I + 1,
    ncol = J + 1
  )


  continuation_matrix <- matrix(
    NA_real_,
    nrow = I + 1,
    ncol = J + 1
  )


  exercise_matrix <- matrix(
    NA_real_,
    nrow = I + 1,
    ncol = J + 1
  )


  exercise_indicator <- matrix(
    FALSE,
    nrow = I + 1,
    ncol = J + 1
  )

  stop_boundary <- rep(
    NA_real_,
    I + 1
  )


  # ==========================================================
  # Terminal condition
  # ==========================================================
  #
  # CHANGE 2:
  # ship_value_func() is already vectorized in X, so the full
  # terminal row can be calculated in one operation.
  # ----------------------------------------------------------

  terminal_exercise_value <- (
    ship_value_func(
      X = X,
      time = table_input$maturity,
      scrap_time = table_input$remaining_ship_life,
      model_par = model_par
    ) -
      strike_at_mat
  )

  exercise_matrix[
    I + 1,
  ] <- terminal_exercise_value

  value_matrix[
    I + 1,
  ] <- pmax(
    terminal_exercise_value,
    0
  )

  exercise_indicator[
    I + 1,
  ] <- (
    terminal_exercise_value >
      0
  )


  # ==========================================================
  # Time-independent finite-difference coefficients
  # ==========================================================
  #
  # CHANGE 3:
  # In the present Løchte specification, kappa, theta_star,
  # sigma, r, alpha, Delta t and Delta X do not vary with time.
  #
  # Therefore a_j, b_j, c_j and both boundary rows are identical
  # at every backward time step. In the original code they were
  # unnecessarily recalculated I times.
  # ----------------------------------------------------------

  interior <- 2:J

  X_interior <- X[
    interior
  ]

  drift_interior <- (
    model_par$kappa *
      (
        model_par$theta_star -
          X_interior
      )
  )


  # Interior coefficients

  a_interior <- model_par$alpha * (

    -drift_interior /
      (2 * X_step) +

      model_par$sigma^2 /
      (2 * X_step^2)

  )


  b_interior <- rep(
    (
      -(1 / t_step) -
        model_par$alpha *
        (
          model_par$sigma^2 /
            X_step^2 +
            model_par$r
        )
    ),
    length(interior)
  )


  c_interior <- model_par$alpha * (

    drift_interior /
      (2 * X_step) +

      model_par$sigma^2 /
      (2 * X_step^2)

  )


  # ----------------------------------------------------------
  # Lower boundary coefficients
  # ----------------------------------------------------------

  drift_lower <- (
    model_par$kappa *
      (
        model_par$theta_star -
          X[1]
      )
  )

  beta_lower <- numeric(
    3
  )

  beta_lower[1] <- (

    model_par$alpha *
      (

        -3 *
          drift_lower /
          (2 * X_step) +

          model_par$sigma^2 /
          (2 * X_step^2) -

          model_par$r

      ) -

      1 /
      t_step

  )


  beta_lower[2] <- model_par$alpha * (

    4 *
      drift_lower /
      (2 * X_step) -

      model_par$sigma^2 /
      X_step^2

  )


  beta_lower[3] <- model_par$alpha * (

    -drift_lower /
      (2 * X_step) +

      model_par$sigma^2 /
      (2 * X_step^2)

  )


  # ----------------------------------------------------------
  # Upper boundary coefficients
  # ----------------------------------------------------------


  # Correct versus published Appendix C.3 signs

  upper_left_sign <- if (use_loechte_C3) -1 else 1
  upper_mid_sign  <- if (use_loechte_C3)  4 else -4

  drift_upper <- (
    model_par$kappa *
      (
        model_par$theta_star -
          X[J + 1]
      )
  )

  beta_upper <- numeric(
    3
  )


  beta_upper[3] <- (

    model_par$alpha *
      (

        3 *
          drift_upper /
          (2 * X_step) +

          model_par$sigma^2 /
          (2 * X_step^2) -

          model_par$r

      ) -

      1 /
      t_step

  )


  # beta_upper[2] <- model_par$alpha * (

  #   -4 *
  #     drift_upper /
  #     (2 * X_step) -

  #     model_par$sigma^2 /
  #     X_step^2

  # )


  # beta_upper[1] <- model_par$alpha * (

  #   drift_upper /
  #     (2 * X_step) +

  #     model_par$sigma^2 /
  #     (2 * X_step^2)

  # )

  beta_upper[2] <- model_par$alpha * (
    upper_mid_sign * drift_upper / (2 * X_step) -
      model_par$sigma^2 / X_step^2
  )

  beta_upper[1] <- model_par$alpha * (
    upper_left_sign * drift_upper / (2 * X_step) +
      model_par$sigma^2 / (2 * X_step^2)
  )


  # ==========================================================
  # Build sparse coefficient matrix A
  # ==========================================================
  #
  # CHANGE 4:
  # The original implementation created a full (J+1)x(J+1)
  # dense matrix at every time step, even though almost every
  # entry is zero.
  #
  # Here we store only the non-zero entries. For J = 10000,
  # this means roughly 30,000 stored coefficients rather than
  # about 100 million matrix entries.
  # ----------------------------------------------------------


  # Interior rows:
  #   A[j, j-1] = a_j
  #   A[j, j]   = b_j
  #   A[j, j+1] = c_j

  row_index <- c(
    rep(
      interior,
      each = 3
    ),
    rep(
      1L,
      3
    ),
    rep(
      J + 1L,
      3
    )
  )


  column_index <- c(
    as.vector(
      rbind(
        interior - 1L,
        interior,
        interior + 1L
      )
    ),
    1:3,
    (J - 1):(J + 1)
  )


  coefficient_values <- c(
    as.vector(
      rbind(
        a_interior,
        b_interior,
        c_interior
      )
    ),
    beta_lower,
    beta_upper
  )


  A <- Matrix::sparseMatrix(
    i = row_index,
    j = column_index,
    x = coefficient_values,
    dims = c(
      J + 1,
      J + 1
    )
  )


  # ----------------------------------------------------------
  # CHANGE 5:
  # Factorize A once.
  #
  # A does not change over time in this model, so there is no
  # reason to perform the expensive matrix factorization at
  # each of the I backward time steps.
  #
  # Each time step now only needs to solve the system using the
  # already factorized matrix.
  # ----------------------------------------------------------

  A_factor <- Matrix::lu(
    A
  )


  # ==========================================================
  # Quantities that can also be precomputed once
  # ==========================================================

  inv_t_step <- 1 / t_step

  inv_2X_step <- 1 / (
    2 * X_step
  )

  inv_X_step_sq <- 1 / (
    X_step^2
  )

  sigma_sq_half <- (
    model_par$sigma^2 /
      2
  )


  # ==========================================================
  # Backward induction
  # ==========================================================

  for (i in (I - 1):0) {


    # --------------------------------------------------------
    # Current and next time
    # --------------------------------------------------------

    time_i <- i * t_step

    time_next <- (
      i + 1
    ) * t_step


    # --------------------------------------------------------
    # Current and next contractual T/C rate
    # --------------------------------------------------------

    # tc_rate_i <- tc_rate_func(
    #   time_i
    # )

    # tc_rate_next <- tc_rate_func(
    #   time_next
    # )

    tc_rate_mid <- tc_rate_func(
    (time_i + time_next) / 2
    )

    tc_rate_i <- tc_rate_mid
    tc_rate_next <- tc_rate_mid


    # --------------------------------------------------------
    # Known next-time row
    # --------------------------------------------------------

    V_next <- value_matrix[
      i + 2,
    ]


    # --------------------------------------------------------
    # Right-hand side
    # --------------------------------------------------------

    d_vector <- numeric(
      J + 1
    )


    # --------------------------------------------------------
    # Interior nodes
    #
    # CHANGE 6:
    # Calculate all J-1 interior nodes simultaneously instead of
    # using an R loop over j.
    # --------------------------------------------------------

    first_derivative_next <- (

      V_next[
        interior + 1L
      ] -

        V_next[
          interior - 1L
        ]

    ) * inv_2X_step


    second_derivative_next <- (

      V_next[
        interior + 1L
      ] -

        2 *
          V_next[
            interior
          ] +

        V_next[
          interior - 1L
        ]

    ) * inv_X_step_sq


    gamma_i <- (
      X_interior -
        tc_rate_i
    ) *
      days_in_year


    gamma_next <- (
      X_interior -
        tc_rate_next
    ) *
      days_in_year


    d_vector[
      interior
    ] <- (

      -model_par$alpha *
        gamma_i -

        V_next[
          interior
        ] *
        inv_t_step -

        (1 - model_par$alpha) *
        (

          drift_interior *
            first_derivative_next +

            sigma_sq_half *
            second_derivative_next -

            model_par$r *
            V_next[
              interior
            ] +

            gamma_next

        )

    )


    # ========================================================
    # Boundary right-hand sides
    # ========================================================


    # --------------------------------------------------------
    # Lower boundary
    # --------------------------------------------------------

    gamma_lower_i <- (
      X[1] -
        tc_rate_i
    ) *
      days_in_year


    gamma_lower_next <- (
      X[1] -
        tc_rate_next
    ) *
      days_in_year


    lower_first_derivative_next <- (

      -V_next[3] +
        4 *
        V_next[2] -
        3 *
        V_next[1]

    ) * inv_2X_step


    lower_second_derivative_next <- (

      V_next[3] -
        2 *
        V_next[2] +
        V_next[1]

    ) * inv_X_step_sq


    d_vector[1] <- (

      -(1 - model_par$alpha) *
        (

          drift_lower *
            lower_first_derivative_next +

            sigma_sq_half *
            lower_second_derivative_next -

            model_par$r *
            V_next[1] +

            gamma_lower_next

        ) -

        model_par$alpha *
        gamma_lower_i -

        V_next[1] *
        inv_t_step

    )


    # --------------------------------------------------------
    # Upper boundary
    # --------------------------------------------------------

    gamma_upper_i <- (
      X[J + 1] -
        tc_rate_i
    ) *
      days_in_year


    gamma_upper_next <- (
      X[J + 1] -
        tc_rate_next
    ) *
      days_in_year


    # upper_first_derivative_next <- (

    #   V_next[J - 1] -
    #     4 *
    #     V_next[J] +
    #     3 *
    #     V_next[J + 1]

    # ) * inv_2X_step

    upper_first_derivative_next <- (
    upper_left_sign * V_next[J - 1] +
      upper_mid_sign * V_next[J] +
      3 * V_next[J + 1]
    ) * inv_2X_step


    upper_second_derivative_next <- (

      V_next[J - 1] -
        2 *
        V_next[J] +
        V_next[J + 1]

    ) * inv_X_step_sq


    d_vector[J + 1] <- (

      -(1 - model_par$alpha) *
        (

          drift_upper *
            upper_first_derivative_next +

            sigma_sq_half *
            upper_second_derivative_next -

            model_par$r *
            V_next[J + 1] +

            gamma_upper_next

        ) -

        model_par$alpha *
        gamma_upper_i -

        V_next[J + 1] *
        inv_t_step

    )


    # ========================================================
    # Solve continuation problem
    # ========================================================
    #
    # CHANGE 7:
    # Reuse the LU factorization instead of calling solve() on
    # a newly-created dense matrix.
    # --------------------------------------------------------

    C_i <- as.numeric(
      Matrix::solve(
        A_factor,
        d_vector
      )
    )


    continuation_matrix[
      i + 1,
    ] <- C_i


#   #   # ========================================================
#   #   # American exercise condition
#   #   # ========================================================

#   #   strike_at_time_i <- strike_func(
#   #     time_i
#   #   )


#   #   # --------------------------------------------------------
#   #   # CHANGE 8:
#   #   # Calculate immediate exercise values for the entire
#   #   # freight-rate grid in one vectorized call.
#   #   # --------------------------------------------------------

#   #   exercise_value <- (

#   #     ship_value_func(
#   #       X = X,
#   #       time = time_i,
#   #       scrap_time = table_input$remaining_ship_life,
#   #       model_par = model_par
#   #     ) -

#   #       strike_at_time_i

#   #   )


#   #   exercise_matrix[
#   #     i + 1,
#   #   ] <- exercise_value


#   #   exercise_indicator[
#   #     i + 1,
#   #   ] <- (
#   #     exercise_value >
#   #       C_i
#   #   )


#   #   value_matrix[
#   #     i + 1,
#   #   ] <- pmax(
#   #     C_i,
#   #     exercise_value
#   #   )

#   # }

#   # ========================================================
# # Exercise condition
# # ========================================================

# if (option_type == "American") {

#   # ------------------------------------------------------
#   # American:
#   # Exercise is possible at every time step
#   # ------------------------------------------------------

#   strike_at_time_i <- strike_func(
#     time_i
#   )

#   exercise_value <- (

#     ship_value_func(
#       X = X,
#       time = time_i,
#       scrap_time = table_input$remaining_ship_life,
#       model_par = model_par
#     ) -

#       strike_at_time_i

#   )


#   exercise_matrix[
#     i + 1,
#   ] <- exercise_value


#   exercise_indicator[
#     i + 1,
#   ] <- (
#     exercise_value >
#       C_i
#   )


#   value_matrix[
#     i + 1,
#   ] <- pmax(
#     C_i,
#     exercise_value
#   )


# } 

  # } 
  # if (option_type == "American") {

  # # ------------------------------------------------------
  # # American:
  # # Exercise is possible from exercise_start_time onward
  # # ------------------------------------------------------

  #   # if (time_i >= table_input$exercise_start_time) {
  #   if (time_i >= exercise_start_time) {

  #     strike_at_time_i <- strike_func(
  #       time_i
  #     )

  #     exercise_value <- (

  #       ship_value_func(
  #         X = X,
  #         time = time_i,
  #         scrap_time = table_input$remaining_ship_life,
  #         model_par = model_par
  #       ) -

  #         strike_at_time_i

  #     )


  #     exercise_matrix[
  #       i + 1,
  #     ] <- exercise_value


  #     exercise_indicator[
  #       i + 1,
  #     ] <- (
  #       exercise_value >
  #         C_i
  #     )


  #     value_matrix[
  #       i + 1,
  #     ] <- pmax(
  #       C_i,
  #       exercise_value
  #     )


  #   } else {

  #     # ----------------------------------------------------
  #     # Lock-up period:
  #     # purchase option cannot be exercised
  #     # ----------------------------------------------------

  #     exercise_matrix[
  #       i + 1,
  #     ] <- NA_real_


  #     exercise_indicator[
  #       i + 1,
  #     ] <- FALSE


  #     value_matrix[
  #       i + 1,
  #     ] <- C_i

  #   }
  
  # } 

  if (option_type == "American") {

  current_row <- i + 1L

  # ------------------------------------------------------
  # Which decisions are available at this time?
  # ------------------------------------------------------

  purchase_allowed <- (
    time_i >= exercise_start_time
  )

  exit_allowed <- (
    current_row %in%
      extension_indices
  )


  # ------------------------------------------------------
  # Purchase value
  # ------------------------------------------------------

  if (purchase_allowed) {

    strike_at_time_i <- strike_func(
      time_i
    )

    exercise_value <- (
      ship_value_func(
        X = X,
        time = time_i,
        scrap_time = table_input$remaining_ship_life,
        model_par = model_par
      ) -
        strike_at_time_i
    )

    exercise_matrix[
      i + 1,
    ] <- exercise_value

  } else {

    # -Inf makes purchase irrelevant in the max operation
    exercise_value <- rep(
      -Inf,
      length(X)
    )

    exercise_matrix[
      i + 1,
    ] <- NA_real_

  }


  # ------------------------------------------------------
  # Contract decision
  # ------------------------------------------------------

  if (exit_allowed) {

    # Three alternatives:
    #
    # 1. Continue charter
    # 2. Buy ship
    # 3. Exit charter entirely
    #
    # Exit value = 0

    value_matrix[
      i + 1,
    ] <- pmax(
      C_i,
      exercise_value,
      0
    )

    exercise_indicator[
      i + 1,
    ] <- (
      purchase_allowed &
        exercise_value >
        pmax(
          C_i,
          0
        )
    )

    stop_nodes <- which(
    C_i < 0 &
      exercise_value < 0
  )

  if (length(stop_nodes) > 0) {

    stop_boundary[
      i + 1
    ] <- max(
      X[
        stop_nodes
      ]
    )

}

  } else if (purchase_allowed) {

    # Purchase option is alive,
    # but the charter cannot simply be abandoned.

    value_matrix[
      i + 1,
    ] <- pmax(
      C_i,
      exercise_value
    )

    exercise_indicator[
      i + 1,
    ] <- (
      exercise_value >
        C_i
    )

  } else {

    # Lock-up period:
    #
    # Cannot buy and cannot terminate.
    # Must continue.

    value_matrix[
      i + 1,
    ] <- C_i

    exercise_indicator[
      i + 1,
    ] <- FALSE

  }

} else if (option_type == "Bermudan") {

  # ------------------------------------------------------
  # Bermudan:
  # Exercise is only possible at specified exercise dates
  # ------------------------------------------------------

  current_row <- i + 1L

  is_exercise_date <- (
    current_row %in%
      exercise_indices
  )


  if (is_exercise_date) {

    # Find which Bermudan exercise date this row represents

    exercise_position <- which(
      exercise_indices ==
        current_row
    )

    strike_at_time_i <- (
      table_input$exercise_strikes[
        exercise_position
      ]
    )


    # Immediate exercise value

    exercise_value <- (

      ship_value_func(
        X = X,
        time = time_i,
        scrap_time = table_input$remaining_ship_life,
        model_par = model_par
      ) -

        strike_at_time_i

    )


    exercise_matrix[
      i + 1,
    ] <- exercise_value


    exercise_indicator[
      i + 1,
    ] <- (
      exercise_value >
        C_i
    )


    value_matrix[
      i + 1,
    ] <- pmax(
      C_i,
      exercise_value
    )


  } else {

    # Exercise not allowed at this time

    exercise_matrix[
      i + 1,
    ] <- NA_real_


    exercise_indicator[
      i + 1,
    ] <- FALSE


    value_matrix[
      i + 1,
    ] <- C_i

  }

}

  }


  # ==========================================================
  # Exercise boundary
  # ==========================================================
  #
  # This section is left deliberately simple. Compared with the
  # repeated linear-system solves above, its computational cost
  # is small, and keeping it close to the original version makes
  # the implementation easier to verify.
  # ----------------------------------------------------------

  exercise_boundary <- rep(
    NA_real_,
    I + 1
  )


  for (i in 1:(I + 1)) {

    exercise_nodes <- which(
      exercise_indicator[
        i,
      ]
    )


    if (
      length(
        exercise_nodes
      ) >
        0
    ) {

      exercise_boundary[i] <- X[
        min(
          exercise_nodes
        )
      ]

    }

  }


  # ==========================================================
  # Return results
  # ==========================================================

  list(

    tc_rate = vapply(
      time_grid,
      tc_rate_func,
      numeric(1)
    ),

    X = X,

    time_grid = time_grid,

    x_min = x_min,

    x_max = x_max,

    X_step = X_step,

    t_step = t_step,

    strike_at_mat = strike_at_mat,

    value_matrix = value_matrix,

    continuation_matrix = continuation_matrix,

    exercise_matrix = exercise_matrix,

    exercise_indicator = exercise_indicator,

    exercise_boundary = exercise_boundary,

    option_type = option_type,

    exercise_times = if (
      option_type == "Bermudan"
    ) {
      table_input$exercise_times
    } else {
      NULL
    },

    exercise_strikes = if (
      option_type == "Bermudan"
    ) {
      table_input$exercise_strikes
    } else {
      NULL
    },

    extension_times = extension_times,

    extension_indices = extension_indices,

    stop_boundary = stop_boundary

  )

}
