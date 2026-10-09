# ============================================================
# Exact European T/C-POP value for Case 1
# ============================================================

exact_european_case1 <- function(
  X,
  time,
  model_par
) {

  days_in_year <- 360

  T <- 15
  scrap_time <- 25
  strike <- 24e6


  # ==========================================================
  # At maturity
  # ==========================================================

  if (abs(time - T) < 1e-12) {

    return(
      pmax(
        ship_value_func(
          X = X,
          time = T,
          scrap_time = scrap_time,
          model_par = model_par
        ) -
          strike,
        0
      )
    )

  }


  # ==========================================================
  # 1. Floating freight-rate component
  # ==========================================================

  floating_value <- days_in_year *
    V_flow_func(
      X = X,
      time = time,
      maturity = T,
      theta_star = model_par$theta_star,
      kappa = model_par$kappa,
      r = model_par$r
    )


  # ==========================================================
  # 2. Remaining fixed T/C payments
  # ==========================================================
  #
  # 0-5:   27,450
  # 5-10:  22,600
  # 10-15: 19,750
  # ==========================================================

  segment_starts <- c(
    0,
    5,
    10
  )

  segment_ends <- c(
    5,
    10,
    15
  )

  segment_rates <- c(
    27450,
    22600,
    19750
  )


  fixed_value <- 0


  for (s in seq_along(segment_rates)) {

    start <- max(
      time,
      segment_starts[s]
    )

    end <- segment_ends[s]


    if (start < end) {

      fixed_value <- fixed_value +

        days_in_year *
        segment_rates[s] *

        exp(
          -model_par$r *
            (start - time)
        ) *

        A_func(
          end - start,
          model_par$r
        )

    }

  }


  # ==========================================================
  # 3. European purchase option
  # ==========================================================

  tau <- T - time

  remaining_ship_life <- (
    scrap_time - T
  )


  # Annualized quantities

  X_ann <- days_in_year * X

  theta_ann <- (
    days_in_year *
      model_par$theta_star
  )

  sigma_ann <- (
    days_in_year *
      model_par$sigma
  )


  # ----------------------------------------------------------
  # Conditional mean
  # ----------------------------------------------------------

  m_t_T <- (
    X_ann *
      exp(
        -model_par$kappa * tau
      ) +

    theta_ann *
      (
        1 -
          exp(
            -model_par$kappa * tau
          )
      )
  )


  # ----------------------------------------------------------
  # Conditional variance
  # ----------------------------------------------------------

  variance_t_T <- (
    sigma_ann^2 /
      (
        2 *
          model_par$kappa
      ) *
      (
        1 -
          exp(
            -2 *
              model_par$kappa *
              tau
          )
      )
  )


  sd_t_T <- sqrt(
    variance_t_T
  )


  # ----------------------------------------------------------
  # Transformed strike
  # ----------------------------------------------------------

  K_bar <- (

    strike +

      theta_ann *
      (
        A_func(
          remaining_ship_life,
          model_par$r +
            model_par$kappa
        ) -

          A_func(
            remaining_ship_life,
            model_par$r
          )
      ) -

      exp(
        -model_par$r *
          remaining_ship_life
      ) *
      model_par$scrap_value

  ) /

    A_func(
      remaining_ship_life,
      model_par$r +
        model_par$kappa
    )


  # ----------------------------------------------------------
  # Zeta
  # ----------------------------------------------------------

  zeta <- (
    m_t_T -
      K_bar
  ) /
    sd_t_T


  # ----------------------------------------------------------
  # Option value
  # ----------------------------------------------------------

  option_value <- (

    exp(
      -model_par$r *
        tau
    ) *

      A_func(
        remaining_ship_life,
        model_par$r +
          model_par$kappa
      ) *

      sd_t_T *

      (
        zeta *
          pnorm(
            zeta
          ) +

          dnorm(
            zeta
          )
      )

  )


  # ==========================================================
  # Total European T/C-POP
  # ==========================================================

  floating_value -
    fixed_value +
    option_value

}





# ============================================================
# Diagnostic European finite-difference solver
#
# boundary_type:
#
# "loechte" =
#     one-sided PDE treatment at boundaries
#
# "exact" =
#     impose exact analytical European values
#     at X_min and X_max
# ============================================================

finite_difference_european_diagnostic <- function(
  tc_rate_func,
  table_input,
  model_par,
  boundary_type = c(
    "loechte",
    "exact"
  ),
  I = 1800L,
  J = 10000L,
  tail_prob = 0.000001
) {

  boundary_type <- match.arg(
    boundary_type
  )


  if (!requireNamespace(
    "Matrix",
    quietly = TRUE
  )) {

    stop(
      "Matrix package required."
    )

  }


  days_in_year <- 360


  # ==========================================================
  # Freight-rate domain
  # ==========================================================

  time_to_maturity <- (
    table_input$maturity -
      table_input$time
  )


  mean_X_T <- (

    table_input$spot_rate_0 *

      exp(
        -model_par$kappa *
          time_to_maturity
      ) +

      model_par$theta_star *

      (
        1 -
          exp(
            -model_par$kappa *
              time_to_maturity
          )
      )

  )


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
          (
            2 *
              model_par$kappa
          )
      )

  )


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


  # ==========================================================
  # Grids
  # ==========================================================

  t_step <- (
    table_input$maturity /
      I
  )


  X_step <- (
    x_max -
      x_min
  ) /
    J


  time_grid <- seq(
    0,
    table_input$maturity,
    length.out = I + 1
  )


  X <- (
    x_min +
      (0:J) *
      X_step
  )


  # ==========================================================
  # Value matrix
  # ==========================================================

  value_matrix <- matrix(
    NA_real_,
    nrow = I + 1,
    ncol = J + 1
  )


  # ==========================================================
  # Terminal condition
  # ==========================================================

  value_matrix[
    I + 1,
  ] <- pmax(

    ship_value_func(
      X = X,
      time = table_input$maturity,
      scrap_time =
        table_input$remaining_ship_life,
      model_par = model_par
    ) -

      table_input$strike,

    0

  )


  # ==========================================================
  # Interior coefficients
  # ==========================================================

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


  a_interior <- model_par$alpha * (

    -drift_interior /
      (
        2 *
          X_step
      ) +

      model_par$sigma^2 /
      (
        2 *
          X_step^2
      )

  )


  b_interior <- rep(

    -(1 / t_step) -

      model_par$alpha *

      (
        model_par$sigma^2 /
          X_step^2 +

          model_par$r
      ),

    length(
      interior
    )

  )


  c_interior <- model_par$alpha * (

    drift_interior /
      (
        2 *
          X_step
      ) +

      model_par$sigma^2 /
      (
        2 *
          X_step^2
      )

  )


  # ==========================================================
  # Build matrix
  # ==========================================================

  if (boundary_type == "exact") {

    # --------------------------------------------------------
    # Exact Dirichlet boundaries:
    #
    # C(X_min,t) = exact value
    # C(X_max,t) = exact value
    #
    # Therefore boundary rows simply become:
    #
    # 1 * C_boundary = known value
    # --------------------------------------------------------

    row_index <- c(

      rep(
        interior,
        each = 3
      ),

      1L,

      J + 1L

    )


    column_index <- c(

      as.vector(
        rbind(
          interior - 1L,
          interior,
          interior + 1L
        )
      ),

      1L,

      J + 1L

    )


    coefficient_values <- c(

      as.vector(
        rbind(
          a_interior,
          b_interior,
          c_interior
        )
      ),

      1,

      1

    )


  } else {

    # ========================================================
    # Løchte boundary treatment
    # ========================================================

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
            (
              2 *
                X_step
            ) +

            model_par$sigma^2 /
            (
              2 *
                X_step^2
            ) -

            model_par$r
        ) -

        1 /
        t_step

    )


    beta_lower[2] <- model_par$alpha * (

      4 *
        drift_lower /
        (
          2 *
            X_step
        ) -

        model_par$sigma^2 /
        X_step^2

    )


    beta_lower[3] <- model_par$alpha * (

      -drift_lower /
        (
          2 *
            X_step
        ) +

        model_par$sigma^2 /
        (
          2 *
            X_step^2
        )

    )


    # --------------------------------------------------------
    # Upper boundary
    # --------------------------------------------------------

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
            (
              2 *
                X_step
            ) +

            model_par$sigma^2 /
            (
              2 *
                X_step^2
            ) -

            model_par$r
        ) -

        1 /
        t_step

    )


    beta_upper[2] <- model_par$alpha * (

      -4 *
        drift_upper /
        (
          2 *
            X_step
        ) -

        model_par$sigma^2 /
        X_step^2

    )


    beta_upper[1] <- model_par$alpha * (

      drift_upper /
        (
          2 *
            X_step
        ) +

        model_par$sigma^2 /
        (
          2 *
            X_step^2
        )

    )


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

  }


  A <- Matrix::sparseMatrix(
    i = row_index,
    j = column_index,
    x = coefficient_values,
    dims = c(
      J + 1,
      J + 1
    )
  )


  A_factor <- Matrix::lu(
    A
  )


  # ==========================================================
  # Precomputations
  # ==========================================================

  inv_t_step <- (
    1 /
      t_step
  )


  inv_2X_step <- (
    1 /
      (
        2 *
          X_step
      )
  )


  inv_X_step_sq <- (
    1 /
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

    time_i <- (
      i *
        t_step
    )


    time_next <- (
      (i + 1) *
        t_step
    )


    tc_rate_i <- tc_rate_func(
      time_i
    )


    tc_rate_next <- tc_rate_func(
      time_next
    )


    V_next <- value_matrix[
      i + 2,
    ]


    d_vector <- numeric(
      J + 1
    )


    # ========================================================
    # Interior RHS
    # ========================================================

    first_derivative_next <- (

      V_next[
        interior + 1L
      ] -

        V_next[
          interior - 1L
        ]

    ) *
      inv_2X_step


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

    ) *
      inv_X_step_sq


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
    # Boundary RHS
    # ========================================================

    if (boundary_type == "exact") {

      # ------------------------------------------------------
      # True analytical boundary values
      # ------------------------------------------------------

      d_vector[1] <- exact_european_case1(
        X = X[1],
        time = time_i,
        model_par = model_par
      )


      d_vector[J + 1] <- exact_european_case1(
        X = X[J + 1],
        time = time_i,
        model_par = model_par
      )


    } else {

      # ======================================================
      # Løchte lower boundary
      # ======================================================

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

      ) *
        inv_2X_step


      lower_second_derivative_next <- (

        V_next[3] -

          2 *
          V_next[2] +

          V_next[1]

      ) *
        inv_X_step_sq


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


      # ======================================================
      # Løchte upper boundary
      # ======================================================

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


      upper_first_derivative_next <- (

        V_next[J - 1] -

          4 *
          V_next[J] +

          3 *
          V_next[J + 1]

      ) *
        inv_2X_step


      upper_second_derivative_next <- (

        V_next[J - 1] -

          2 *
          V_next[J] +

          V_next[J + 1]

      ) *
        inv_X_step_sq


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

    }


    # ========================================================
    # Solve
    # ========================================================

    value_matrix[
      i + 1,
    ] <- as.numeric(

      Matrix::solve(
        A_factor,
        d_vector
      )

    )

  }


  # ==========================================================
  # Return
  # ==========================================================

  list(

    X = X,

    time_grid = time_grid,

    value_matrix = value_matrix,

    x_min = x_min,

    x_max = x_max,

    boundary_type = boundary_type

  )

}



model_par <- list(

  r = 0.05,

  theta_star = 20000,

  kappa = 0.25,

  scrap_value = 5e6,

  sigma = 5000,

  alpha = 0.5

)

european_fd_input <- list(

  spot_rate_0 = 20000,

  time = 0,

  maturity = 15,

  remaining_ship_life = 25,

  strike = 24e6

)


tc_rate_func <- function(t) {

  if (t < 5) {

    27450

  } else if (t < 10) {

    22600

  } else {

    19750

  }

}


model_par_k1 <- model_par

model_par_k1$kappa <- 1


# ============================================================
# Løchte boundary method
# ============================================================

result_loechte <- finite_difference_european_diagnostic(
  tc_rate_func = tc_rate_func,
  table_input = european_fd_input,
  model_par = model_par_k1,
  boundary_type = "loechte",
  # I = 1800L,
  # J = 10000L,
  # tail_prob = 0.000001
)


# ============================================================
# Exact analytical boundaries
# ============================================================

result_exact <- finite_difference_european_diagnostic(
  tc_rate_func = tc_rate_func,
  table_input = european_fd_input,
  model_par = model_par_k1,
  boundary_type = "exact",
  I = 1800L,
  J = 10000L,
  tail_prob = 0.000001
)
beep(sound = 8)



spot_rates_check <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)

value_loechte <- approx(
  x = result_loechte$X,
  y = result_loechte$value_matrix[1, ],
  xout = spot_rates_check
)$y / 1e6



value_exact_boundary <- approx(
  x = result_exact$X,
  y = result_exact$value_matrix[1, ],
  xout = spot_rates_check
)$y / 1e6


value_closed_form <- sapply(
  spot_rates_check,
  function(X0) {

    exact_european_case1(
      X = X0,
      time = 0,
      model_par = model_par_k1
    ) / 1e6

  }
)


comparison <- data.frame(

  X0 = spot_rates_check,

  FD_Loechte = round(
    value_loechte,
    6
  ),

  FD_ExactBoundary = round(
    value_exact_boundary,
    6
  ),

  ClosedForm = round(
    value_closed_form,
    6
  )

)


comparison$Error_Loechte <- (
  comparison$FD_Loechte -
    comparison$ClosedForm
)


comparison$Error_ExactBoundary <- (
  comparison$FD_ExactBoundary -
    comparison$ClosedForm
)


print(
  comparison
)









## Find the X(0) the Loechte European option price corresponds to:

# ============================================================
# Find the effective X(0) that reproduces L&G's European value
# ============================================================

target_loechte <- 6.844e6

objective <- function(X0) {

  exact_european_case1(
    X = X0,
    time = 0,
    model_par = model_par_k1
  ) -
    target_loechte

}

effective_X <- uniroot(
  objective,
  interval = c(
    30000,
    35000
  )
)$root

effective_X

target_loechte_low <- -3.002e6

objective_low <- function(X0) {

  exact_european_case1(
    X = X0,
    time = 0,
    model_par = model_par_k1
  ) -
    target_loechte_low

}

effective_X_low <- uniroot(
  objective_low,
  interval = c(
    5000,
    10000
  )
)$root

effective_X_low



# ============================================================
# L&G European Table 7 values
# ============================================================

loechte_european <- matrix(
  c(
    -15.970, -7.795, -4.709, -3.002,
     -9.975, -4.528, -2.484, -1.413,
     -3.979, -1.256, -0.234,  0.301,
      2.017,  2.016,  2.016,  2.015,
      8.014,  5.289,  4.265,  3.729,
     14.009,  8.560,  6.513,  5.440,
     20.003, 11.822,  8.709,  6.844
  ),
  nrow = 7,
  byrow = TRUE
)

rownames(loechte_european) <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)

colnames(loechte_european) <- c(
  0.25,
  0.50,
  0.75,
  1.00
)

table_7_kappa <- c(
  0.25,
  0.50,
  0.75,
  1.00
)

table_7_spot_rates <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)



# ============================================================
# Reverse-engineer effective X(0)
# ============================================================

effective_X_table <- matrix(
  NA_real_,
  nrow = nrow(loechte_european),
  ncol = ncol(loechte_european)
)

rownames(effective_X_table) <- rownames(
  loechte_european
)

colnames(effective_X_table) <- colnames(
  loechte_european
)


for (k in seq_along(table_7_kappa)) {

  model_par_temp <- model_par

  model_par_temp$kappa <- table_7_kappa[k]


  for (i in seq_along(table_7_spot_rates)) {

    target <- (
      loechte_european[i, k] *
        1e6
    )


    objective <- function(X0) {

      exact_european_case1(
        X = X0,
        time = 0,
        model_par = model_par_temp
      ) -
        target

    }


    effective_X_table[i, k] <- uniroot(
      objective,
      interval = c(
        -10000,
        50000
      )
    )$root

  }

}


round(
  effective_X_table,
  1
)









# # ============================================================
# # Model parameters
# # ============================================================

# model_par <- list(

#   r = 0.05,

#   theta_star = 20000,

#   # kappa = 0.25,
#   kappa = 1.00,

#   scrap_value = 5e6,

#   sigma = 5000,

#   alpha = 0.5

# )


# # ============================================================
# # Case 1 contract input
# # ============================================================

# case_1_input <- list(

#   # Current spot freight rate
#   spot_rate_0 = 35000,

#   # Current time
#   time = 0,

#   # Final purchase-option maturity
#   maturity = 15,

#   # End of economic ship life
#   remaining_ship_life = 25,

#   # Bermudan purchase opportunities
#   exercise_times = c(
#     5,
#     10,
#     15
#   ),

#   # Corresponding purchase prices
#   exercise_strikes = c(
#     61e6,
#     44e6,
#     24e6
#   )

# )


# # ============================================================
# # Contracted T/C rate
# # ============================================================


# tc_rate_func <- function(t) {

#   if (t < 5) {

#     return(27450)

#   } else if (t < 10) {

#     return(22600)

#   } else {

#     return(19750)

#   }

# }

# # ============================================================
# # Run Bermudan finite-difference model
# # ============================================================

# case_1_result <- finite_difference_tc_pop(
#   tc_rate_func = tc_rate_func,
#   table_input = case_1_input,
#   model_par = model_par,
#   option_type = "Bermudan",
#   I = 1800L,
#   J = 10000L,
#   tail_prob = 0.0001
# )

# beep(sound = 4)









source("finite_differences_functions_hybrid.R")
source("case1_hybrid_table7.R")

# Hybrid method with correct upper derivative
table_7_hybrid_correct <- case1_hybrid_table7(
  I_full = 1200L,
  J = 1000L,
  tail_prob = 3e-7,
  use_loechte_C3 = FALSE
)

# Hybrid method with printed C.3 signs
table_7_hybrid_loechte <- case1_hybrid_table7(
  I_full = 1200L,
  J = 1000L,
  tail_prob = 3e-7,
  use_loechte_C3 = TRUE
)

# Compare the two
print(round(table_7_hybrid_correct, 3))
print(round(table_7_hybrid_loechte, 3))

# Differences from published Table 7
print(round(
  table_7_hybrid_correct - loechte_table_7_bermudan,
  3
))

print(round(
  table_7_hybrid_loechte - loechte_table_7_bermudan,
  3
))





# ============================================================
# Analytical benchmark: Always purchase the ship at t = 5
# ============================================================

buy_at_5 <- function(X, kappa) {

  mp <- model_par
  mp$kappa <- kappa

  ship_value_func(
    X = X,
    time = 0,
    scrap_time = 25,
    model_par = mp
  ) -
    360 * 27450 * A_func(5, mp$r) -
    exp(-5 * mp$r) * 61e6
}


# Exact strategy values in USD millions
table_7_buy_at_5 <- sapply(
  table_7_kappa,
  function(k) {
    buy_at_5(table_7_spot_rates, k) / 1e6
  }
)

rownames(table_7_buy_at_5) <- table_7_spot_rates
colnames(table_7_buy_at_5) <- table_7_kappa

cat("\nAnalytical value of purchasing at t = 5:\n")
print(round(table_7_buy_at_5, 3))


# ============================================================
# Compare your hybrid results against the analytical benchmark
# ============================================================

cat("\nHybrid FD minus analytical buy-at-5 value:\n")

print(round(
  table_7_hybrid_correct - table_7_buy_at_5,
  3
))


# ============================================================
# Check whether published values violate the lower bound
# ============================================================

cat("\nLøchte minus analytical buy-at-5 value:\n")

print(round(
  loechte_table_7_bermudan - table_7_buy_at_5,
  3
))

cat("\nPublished entries below the analytical lower bound:\n")

print(
  which(
    loechte_table_7_bermudan <
      table_7_buy_at_5 - 0.001,
    arr.ind = TRUE
  )
)
