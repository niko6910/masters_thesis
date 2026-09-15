# This file implements the finite difference method in L&G

source("loechte_functions.R")


model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = 0.25,
  
  # Scrap value of the ship
  scrap_value = 5e6,

  # Freight rate volatility
  sigma = c(5000),

  alpha = 0.5

)

table_6_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    20000
  ),
  
  # Current time
  time = 0,

  # Time to Maturity of the option, in years
  maturity = 5,
  
  # Remaining economic life of the ship, in years
  remaining_ship_life = 25,

  # Strike price of the option
  strike_at_0 = 102e6,
  
#     # Previously fixed T/C rates
#   previously_fixed_rate = c(
#     19500,
#     20000,
#     22500,
#     25000
#   )
  previously_fixed_rate = 19500

)

linear_strike <- function(table_input){
    table_input$strike_at_0 -
    (table_input$strike_at_0 - table_input$strike_at_mat) *
    (table_input$time / table_input$maturity)
}

# linear_strike(table_6_input)

# Defining the strike at maturity to be expected ship value at maturity at time t
strike_at_mat <- ship_value_func(X = table_6_input$spot_rate_0,
                                 time = table_6_input$maturity,
                                 scrap_time = table_6_input$remaining_ship_life,
                                 model_par = model_par)


# ------------------------------------------------------------
# Finite-difference freight-rate bounds
# ------------------------------------------------------------

# Probability allowed outside each side of the grid
tail_prob <- 0.0001


# Conditional mean of X(T) given X(0)
mean_X_T <- (
  table_6_input$spot_rate_0 *
    exp(
      -model_par$kappa *
        (
          table_6_input$maturity -
            table_6_input$time
        )
    ) +
  model_par$theta_star *
    (
      1 -
        exp(
          -model_par$kappa *
            (
              table_6_input$maturity -
                table_6_input$time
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
                table_6_input$maturity -
                  table_6_input$time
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


# Check probabilities outside the grid
x_min_prob <- pnorm(
  x_min,
  mean = mean_X_T,
  sd = sd_X_T
)

x_max_prob <- 1 - pnorm(
  x_max,
  mean = mean_X_T,
  sd = sd_X_T
)


# These are chose such that we have integer values of I and J
# Number of time steps
I <- 1800L # 360 * 5
t_step <- table_6_input$maturity / I

# Number of freight-rate steps
J <- 1000L
X_step <- (x_max - x_min) / J

# ------------------------------------------------------------
# Freight-rate grid
# ------------------------------------------------------------

X <- rep(0, J + 1)

for (j in 1:(J + 1)) {
  X[j] <- x_min + (j - 1) * X_step
}


# ------------------------------------------------------------
# Matrix initialization
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# Terminal condition
# ------------------------------------------------------------

for (j in 1:(J + 1)) {

  exercise_matrix[I + 1, j] <-
    ship_value_func(
      X = X[j],
      time = table_6_input$maturity,
      scrap_time = table_6_input$remaining_ship_life,
      model_par = model_par
    ) -
    strike_at_mat

  value_matrix[I + 1, j] <- max(
    exercise_matrix[I + 1, j],
    0
  )

  exercise_indicator[I + 1, j] <-
    exercise_matrix[I + 1, j] > 0
}


# ------------------------------------------------------------
# Backward induction
# ------------------------------------------------------------

# We need to fix it such that it becomes a function of the previously fixed T/C rates
# Furthermore I think we can make D1 and D2 functions as well.

for (i in (I - 1):0) {

  a_vector <- rep(NA_real_, J + 1)
  b_vector <- rep(NA_real_, J + 1)
  c_vector <- rep(NA_real_, J + 1)
  d_vector <- rep(NA_real_, J + 1)

  # Interior nodes:
  # R indices j = 2, ..., J

  for (j in 2:J) {

    a_vector[j] <- model_par$alpha * (
      -model_par$kappa *
        (model_par$theta_star - X[j]) /
        (2 * X_step) +
        model_par$sigma^2 /
        (2 * X_step^2)
    )

    b_vector[j] <- -(1 / t_step) -
      model_par$alpha * (
        model_par$sigma^2 / X_step^2 +
        model_par$r
      )

    c_vector[j] <- model_par$alpha * (
      model_par$kappa *
        (model_par$theta_star - X[j]) /
        (2 * X_step) +
        model_par$sigma^2 /
        (2 * X_step^2)
    )

    d_vector[j] <-
    -model_par$alpha *
        (X[j] - table_6_input$previously_fixed_rate) -

    value_matrix[i + 2, j] / t_step -

    (1 - model_par$alpha) * (

        model_par$kappa *
        (model_par$theta_star - X[j]) *
        (
            value_matrix[i + 2, j + 1] -
            value_matrix[i + 2, j - 1]
        ) /
        (2 * X_step) +

        model_par$sigma^2 / 2 *
        (
            value_matrix[i + 2, j + 1] -
            2 * value_matrix[i + 2, j] +
            value_matrix[i + 2, j - 1]
        ) /
        X_step^2 -

        model_par$r *
        value_matrix[i + 2, j] +

        (X[j] - table_6_input$previously_fixed_rate)

    )
    # Note we use i + 2 because we are using the value matrix at time i + 1
    # The value matrix is indexed from 1 to I + 1, and the time i is indexed from 0 to I, 
    # so the value matrix at time i + 1 corresponds to row i + 2 in the value matrix.

  }

  # Define boundary conditions for X_min and X_max

  beta_lower <- numeric(3)
  beta_upper <- numeric(3)

  beta_lower[1] <- model_par$alpha * (
    -3 * model_par$kappa *
      (model_par$theta_star - X[1]) /
      (2 * X_step) +
      model_par$sigma^2 /
      (2 * X_step^2)
      - model_par$r
  ) - 1/t_step

  beta_lower[2] <- model_par$alpha * (
    4 * model_par$kappa *
      (model_par$theta_star - X[1]) /
      (2 * X_step) -
      model_par$sigma^2 /
      (X_step^2)
  )

  beta_lower[3] <- model_par$alpha * (
    -model_par$kappa *
      (model_par$theta_star - X[1]) /
      (2 * X_step) +
      model_par$sigma^2 /
      (2 * X_step^2)
  )

  d_vector[1] <- -(1-model_par$alpha) * (
        model_par$kappa *
        (model_par$theta_star - X[1]) *
        (-value_matrix[i + 2, 3] + 4 * value_matrix[i + 2, 2] - 3 * value_matrix[i + 2, 1]) /
        (2 * X_step) +
        model_par$sigma^2 / 2 *
            (
            value_matrix[i + 2, 3] - 2 * value_matrix[i + 2, 2] + value_matrix[i + 2, 1]
            ) / X_step^2 -
        model_par$r *
        value_matrix[i + 2, 1] +
        (X[1] - table_6_input$previously_fixed_rate)
    ) -
    model_par$alpha * (
        X[1] - table_6_input$previously_fixed_rate) -
        value_matrix[i + 2, 1] / t_step

  # Note a few sign differences in the boundary conditions compared to the lower bound
  # This is due to the fact that we are using a backward difference for the upper bound, 
  # and a forward difference for the lower bound.

  beta_upper[3] <- model_par$alpha * (
    3 * model_par$kappa *
      (model_par$theta_star - X[J + 1]) /
      (2 * X_step) +
      model_par$sigma^2 /
      (2 * X_step^2)
      - model_par$r
  ) - 1/t_step

  beta_upper[2] <- model_par$alpha * (
    -4 * model_par$kappa *
      (model_par$theta_star - X[J + 1]) /
      (2 * X_step) -
      model_par$sigma^2 /
      (X_step^2)
  )

  beta_upper[1] <- model_par$alpha * (
    model_par$kappa *
      (model_par$theta_star - X[J + 1]) /
      (2 * X_step) +
      model_par$sigma^2 /
      (2 * X_step^2)
  )

  d_vector[J + 1] <- -(1-model_par$alpha) * (
        model_par$kappa *
        (model_par$theta_star - X[J + 1]) *
        (value_matrix[i + 2, J - 1] - 4 * value_matrix[i + 2, J] + 3 * value_matrix[i + 2, J + 1]) /
        (2 * X_step) +
        model_par$sigma^2 / 2 *
            (
            value_matrix[i + 2, J - 1] - 2 * value_matrix[i + 2, J] + value_matrix[i + 2, J + 1]
            ) / X_step^2 -
        model_par$r *
        value_matrix[i + 2, J + 1] +
        (X[J + 1] - table_6_input$previously_fixed_rate)
    ) -
    model_par$alpha * (
        X[J + 1] - table_6_input$previously_fixed_rate) -
        value_matrix[i + 2, J + 1] / t_step

  
  # Building matrix A for the linear system A * C_i = d_i
  A <- matrix(0, nrow = J + 1, ncol = J + 1)

  A[1, 1:3] <- beta_lower
  A[J + 1, (J - 1):(J + 1)] <- beta_upper

  for (j in 2:J) {
    A[j, j - 1] <- a_vector[j]
    A[j, j] <- b_vector[j]
    A[j, j + 1] <- c_vector[j]
  }



  # Build matrix A
  # Solve A %*% C_i = d
  # Apply American exercise condition

  C_i <- solve(A, d_vector)

  continuation_matrix[i + 1, ] <- C_i

  time_i <- i * t_step

  strike_at_time_i <- linear_strike(
    list(
      strike_at_0 = table_6_input$strike_at_0,
      strike_at_mat = strike_at_mat,
      time = time_i,
      maturity = table_6_input$maturity
    )
  )

for (j in 1:(J + 1)) {

  exercise_value <- ship_value_func(
  X = X[j],
  time = time_i,
  scrap_time = table_6_input$remaining_ship_life,
  model_par = model_par
) - strike_at_time_i

exercise_matrix[i + 1, j] <- exercise_value

exercise_indicator[i + 1, j] <-
  exercise_value > C_i[j]

value_matrix[i + 1, j] <- max(
  C_i[j],
  exercise_value
)

}

}