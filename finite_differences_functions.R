# ============================================================
# Finite Difference Method for American T/C-POP
# Løchte & De Giovanni
# ============================================================

source("loechte_functions.R")


# ============================================================
# Helper function: linear strike
# ============================================================

linear_strike <- function(
  time,
  strike_at_0,
  strike_at_mat,
  maturity
) {

  strike_at_0 -
    (strike_at_0 - strike_at_mat) *
    (time / maturity)

}


# ============================================================
# Finite difference function
# ============================================================

finite_difference_tc_pop <- function(
  fixed_rate,
  table_input,
  model_par,
  I = 1800L,
  J = 1000L,
  tail_prob = 0.0001
) {

  # ----------------------------------------------------------
  # General settings
  # ----------------------------------------------------------

  days_in_year <- 360


  # ----------------------------------------------------------
  # Contractual T/C rate
  # ----------------------------------------------------------
  #
  # For now the contractual rate is constant.
  #
  # We deliberately access it through a function so that later
  # this can easily be replaced by a time-varying T/C rate.
  # ----------------------------------------------------------

  tc_rate_func <- function(t) {
    fixed_rate
  }


  # ----------------------------------------------------------
  # Strike at maturity
  # ----------------------------------------------------------

  strike_at_mat <- ship_value_func(
    X = table_input$spot_rate_0,
    time = table_input$maturity,
    scrap_time = table_input$remaining_ship_life,
    model_par = model_par
  )


  # ----------------------------------------------------------
  # Finite-difference freight-rate bounds
  # ----------------------------------------------------------

  # Conditional mean of X(T) given X(0)

  mean_X_T <- (
    table_input$spot_rate_0 *
      exp(
        -model_par$kappa *
          (
            table_input$maturity -
              table_input$time
          )
      ) +
      model_par$theta_star *
      (
        1 -
          exp(
            -model_par$kappa *
              (
                table_input$maturity -
                  table_input$time
              )
          )
      )
  )


  # Conditional standard deviation of X(T) given X(0)

  sd_X_T <- (
    model_par$sigma *
      sqrt(
        (
          1 -
            exp(
              -2 *
                model_par$kappa *
                (
                  table_input$maturity -
                    table_input$time
                )
            )
        ) /
          (2 * model_par$kappa)
      )
  )


  # Lower and upper grid boundaries

  x_min <- qnorm(
    tail_prob,
    mean = mean_X_T,
    sd = sd_X_T
  )

  x_max <- qnorm(
    1 - tail_prob,
    mean = mean_X_T,
    sd = sd_X_T
  )


  # ----------------------------------------------------------
  # Step lengths
  # ----------------------------------------------------------

  t_step <- table_input$maturity / I

  X_step <- (x_max - x_min) / J


  # ----------------------------------------------------------
  # Time grid
  # ----------------------------------------------------------

  time_grid <- seq(
    0,
    table_input$maturity,
    length.out = I + 1
  )


  # ----------------------------------------------------------
  # Freight-rate grid
  # ----------------------------------------------------------

  X <- rep(
    0,
    J + 1
  )

  for (j in 1:(J + 1)) {

    X[j] <- (
      x_min +
        (j - 1) *
        X_step
    )

  }


  # ----------------------------------------------------------
  # Matrix initialization
  # ----------------------------------------------------------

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


  # ----------------------------------------------------------
  # Terminal condition
  # ----------------------------------------------------------

  for (j in 1:(J + 1)) {

    exercise_matrix[I + 1, j] <- (
      ship_value_func(
        X = X[j],
        time = table_input$maturity,
        scrap_time = table_input$remaining_ship_life,
        model_par = model_par
      ) -
        strike_at_mat
    )


    value_matrix[I + 1, j] <- max(
      exercise_matrix[I + 1, j],
      0
    )


    exercise_indicator[I + 1, j] <- (
      exercise_matrix[I + 1, j] > 0
    )

  }


  # ----------------------------------------------------------
  # Backward induction
  # ----------------------------------------------------------

  for (i in (I - 1):0) {


    # --------------------------------------------------------
    # Current and next time
    # --------------------------------------------------------

    time_i <- i * t_step

    time_next <- (i + 1) * t_step


    # --------------------------------------------------------
    # Current and next contractual T/C rate
    # --------------------------------------------------------
    #
    # These are identical for the present fixed-rate case.
    #
    # Keeping both explicitly makes the structure ready for
    # a time-dependent T/C rate later.
    # --------------------------------------------------------

    tc_rate_i <- tc_rate_func(
      time_i
    )

    tc_rate_next <- tc_rate_func(
      time_next
    )


    # --------------------------------------------------------
    # Initialize coefficient vectors
    # --------------------------------------------------------

    a_vector <- rep(
      NA_real_,
      J + 1
    )

    b_vector <- rep(
      NA_real_,
      J + 1
    )

    c_vector <- rep(
      NA_real_,
      J + 1
    )

    d_vector <- rep(
      NA_real_,
      J + 1
    )


    # --------------------------------------------------------
    # Interior nodes
    #
    # R indices:
    #
    # j = 2, ..., J
    # --------------------------------------------------------

    for (j in 2:J) {


      # ------------------------------------------------------
      # Left coefficient
      # ------------------------------------------------------

      a_vector[j] <- model_par$alpha * (

        -model_par$kappa *
          (
            model_par$theta_star -
              X[j]
          ) /
          (2 * X_step) +

          model_par$sigma^2 /
          (2 * X_step^2)

      )


      # ------------------------------------------------------
      # Center coefficient
      # ------------------------------------------------------

      b_vector[j] <- (

        -(1 / t_step) -

          model_par$alpha *
          (
            model_par$sigma^2 /
              X_step^2 +

              model_par$r
          )

      )


      # ------------------------------------------------------
      # Right coefficient
      # ------------------------------------------------------

      c_vector[j] <- model_par$alpha * (

        model_par$kappa *
          (
            model_par$theta_star -
              X[j]
          ) /
          (2 * X_step) +

          model_par$sigma^2 /
          (2 * X_step^2)

      )


      # ------------------------------------------------------
      # Running cash flow
      # ------------------------------------------------------

      gamma_i <- (
        X[j] -
          tc_rate_i
      ) *
        days_in_year


      gamma_next <- (
        X[j] -
          tc_rate_next
      ) *
        days_in_year


      # ------------------------------------------------------
      # Right-hand side
      # ------------------------------------------------------

      d_vector[j] <- (

        -model_par$alpha *
          gamma_i -

          value_matrix[i + 2, j] /
          t_step -

          (1 - model_par$alpha) *
          (

            model_par$kappa *
              (
                model_par$theta_star -
                  X[j]
              ) *
              (
                value_matrix[i + 2, j + 1] -
                  value_matrix[i + 2, j - 1]
              ) /
              (2 * X_step) +

              model_par$sigma^2 /
              2 *
              (
                value_matrix[i + 2, j + 1] -
                  2 *
                  value_matrix[i + 2, j] +
                  value_matrix[i + 2, j - 1]
              ) /
              X_step^2 -

              model_par$r *
              value_matrix[i + 2, j] +

              gamma_next

          )

      )

    }


    # ========================================================
    # Boundary conditions
    # ========================================================


    # --------------------------------------------------------
    # Lower boundary
    # --------------------------------------------------------

    beta_lower <- numeric(
      3
    )


    beta_lower[1] <- (

      model_par$alpha *
        (

          -3 *
            model_par$kappa *
            (
              model_par$theta_star -
                X[1]
            ) /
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
        model_par$kappa *
        (
          model_par$theta_star -
            X[1]
        ) /
        (2 * X_step) -

        model_par$sigma^2 /
        X_step^2

    )


    beta_lower[3] <- model_par$alpha * (

      -model_par$kappa *
        (
          model_par$theta_star -
            X[1]
        ) /
        (2 * X_step) +

        model_par$sigma^2 /
        (2 * X_step^2)

    )


    # Running cash flows at lower boundary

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


    # Lower-bound right-hand side

    d_vector[1] <- (

      -(1 - model_par$alpha) *
        (

          model_par$kappa *
            (
              model_par$theta_star -
                X[1]
            ) *
            (
              -value_matrix[i + 2, 3] +
                4 *
                value_matrix[i + 2, 2] -
                3 *
                value_matrix[i + 2, 1]
            ) /
            (2 * X_step) +

            model_par$sigma^2 /
            2 *
            (
              value_matrix[i + 2, 3] -
                2 *
                value_matrix[i + 2, 2] +
                value_matrix[i + 2, 1]
            ) /
            X_step^2 -

            model_par$r *
            value_matrix[i + 2, 1] +

            gamma_lower_next

        ) -

        model_par$alpha *
        gamma_lower_i -

        value_matrix[i + 2, 1] /
        t_step

    )


    # --------------------------------------------------------
    # Upper boundary
    # --------------------------------------------------------

    beta_upper <- numeric(
      3
    )


    beta_upper[3] <- (

      model_par$alpha *
        (

          3 *
            model_par$kappa *
            (
              model_par$theta_star -
                X[J + 1]
            ) /
            (2 * X_step) +

            model_par$sigma^2 /
            (2 * X_step^2) -

            model_par$r

        ) -

        1 /
        t_step

    )


    beta_upper[2] <- model_par$alpha * (

      -4 *
        model_par$kappa *
        (
          model_par$theta_star -
            X[J + 1]
        ) /
        (2 * X_step) -

        model_par$sigma^2 /
        X_step^2

    )


    beta_upper[1] <- model_par$alpha * (

      model_par$kappa *
        (
          model_par$theta_star -
            X[J + 1]
        ) /
        (2 * X_step) +

        model_par$sigma^2 /
        (2 * X_step^2)

    )


    # Running cash flows at upper boundary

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


    # Upper-bound right-hand side

    d_vector[J + 1] <- (

      -(1 - model_par$alpha) *
        (

          model_par$kappa *
            (
              model_par$theta_star -
                X[J + 1]
            ) *
            (
              value_matrix[i + 2, J - 1] -
                4 *
                value_matrix[i + 2, J] +
                3 *
                value_matrix[i + 2, J + 1]
            ) /
            (2 * X_step) +

            model_par$sigma^2 /
            2 *
            (
              value_matrix[i + 2, J - 1] -
                2 *
                value_matrix[i + 2, J] +
                value_matrix[i + 2, J + 1]
            ) /
            X_step^2 -

            model_par$r *
            value_matrix[i + 2, J + 1] +

            gamma_upper_next

        ) -

        model_par$alpha *
        gamma_upper_i -

        value_matrix[i + 2, J + 1] /
        t_step

    )


    # ========================================================
    # Build matrix A
    #
    # Solve:
    #
    # A C_i = d_i
    # ========================================================

    A <- matrix(
      0,
      nrow = J + 1,
      ncol = J + 1
    )


    # Lower boundary row

    A[
      1,
      1:3
    ] <- beta_lower


    # Upper boundary row

    A[
      J + 1,
      (J - 1):(J + 1)
    ] <- beta_upper


    # Interior rows

    for (j in 2:J) {

      A[j, j - 1] <- a_vector[j]

      A[j, j] <- b_vector[j]

      A[j, j + 1] <- c_vector[j]

    }


    # --------------------------------------------------------
    # Solve continuation problem
    # --------------------------------------------------------

    C_i <- solve(
      A,
      d_vector
    )


    continuation_matrix[
      i + 1,
    ] <- C_i


    # ========================================================
    # American exercise condition
    # ========================================================


    # --------------------------------------------------------
    # Strike at current time
    # --------------------------------------------------------

    strike_at_time_i <- linear_strike(

      time = time_i,

      strike_at_0 =
        table_input$strike_at_0,

      strike_at_mat =
        strike_at_mat,

      maturity =
        table_input$maturity

    )


    # --------------------------------------------------------
    # Compare continuation with immediate exercise
    # --------------------------------------------------------

    for (j in 1:(J + 1)) {


      exercise_value <- (

        ship_value_func(
          X = X[j],
          time = time_i,
          scrap_time = table_input$remaining_ship_life,
          model_par = model_par
        ) -

          strike_at_time_i

      )


      exercise_matrix[
        i + 1,
        j
      ] <- exercise_value


      exercise_indicator[
        i + 1,
        j
      ] <- (

        exercise_value >
          C_i[j]

      )


      value_matrix[
        i + 1,
        j
      ] <- max(

        C_i[j],

        exercise_value

      )

    }

  }


  # ==========================================================
  # Exercise boundary
  # ==========================================================

  exercise_boundary <- rep(
    NA_real_,
    I + 1
  )


  for (i in 1:(I + 1)) {

    exercise_nodes <- which(
      exercise_indicator[i, ]
    )


    if (length(exercise_nodes) > 0) {

      exercise_boundary[i] <- X[
        min(exercise_nodes)
      ]

    }

  }


  # ==========================================================
  # Return results
  # ==========================================================

  list(

    fixed_rate = fixed_rate,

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

    exercise_boundary = exercise_boundary

  )

}