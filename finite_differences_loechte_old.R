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
  previously_fixed_rate = 25000

)

linear_strike <- function(table_input){
    table_input$strike_at_0 -
    (table_input$strike_at_0 - table_input$strike_at_mat) *
    (table_input$time / table_input$maturity)
}

days_in_year <- 360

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
        (X[j] - table_6_input$previously_fixed_rate) * days_in_year -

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

        (X[j] - table_6_input$previously_fixed_rate) * days_in_year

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
        (X[1] - table_6_input$previously_fixed_rate) * days_in_year
    ) -
    model_par$alpha * (
        X[1] - table_6_input$previously_fixed_rate) * days_in_year -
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
        (X[J + 1] - table_6_input$previously_fixed_rate) * days_in_year
    ) -
    model_par$alpha * (
        X[J + 1] - table_6_input$previously_fixed_rate) * days_in_year -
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


# Check the terminal condition
{
terminal_expected <- pmax(
  exercise_matrix[I + 1, ],
  0
)

max(abs(
  value_matrix[I + 1, ] -
  terminal_expected
))

stopifnot(
  all.equal(
    value_matrix[I + 1, ],
    terminal_expected
  )
)
}

# Check the American max condition everywhere
{
  min(
  value_matrix[1:I, ] -
  continuation_matrix[1:I, ],
  na.rm = TRUE
)

min(
  value_matrix[1:I, ] -
  exercise_matrix[1:I, ],
  na.rm = TRUE
)
}

# Both 0, so the American condition is satisfied.
{
indicator_check <-
  exercise_matrix[1:I, ] >
  continuation_matrix[1:I, ]

all(
  exercise_indicator[1:I, ] ==
  indicator_check,
  na.rm = TRUE
)
}

# Check monotonicity in the freight rate
# Higher freight rates should lead to higher option values
{
all(diff(value_matrix[1, ]) >= -1e-6)

check_rows <- c(
  1,
  round(I / 4),
  round(I / 2),
  round(3 * I / 4),
  I
)

sapply(
  check_rows,
  function(row) {
    all(diff(value_matrix[row, ]) >= -1e-6)
  }
)

# Inspect exercise boundary 
exercise_boundary <- rep(NA_real_, I + 1)

for (i in 1:(I + 1)) {

  exercise_nodes <- which(
    exercise_indicator[i, ]
  )

  if (length(exercise_nodes) > 0) {
    exercise_boundary[i] <-
      X[min(exercise_nodes)]
  }
}
}

# Plot of the continuation value, exercise value, and contract value at time 0
{
plot(
  X,
  continuation_matrix[1, ],
  type = "l",
  xlab = "Freight rate",
  ylab = "Value"
)

lines(
  X,
  exercise_matrix[1, ],
  lty = 2
)

lines(
  X,
  value_matrix[1, ],
  lty = 3
)

legend(
  "topleft",
  legend = c(
    "Continuation",
    "Exercise",
    "Contract value"
  ),
  lty = c(1, 2, 3)
)
}
# We know that the exercise-value curve is approximately linear in X. 
# The ship value is affine in X and the strike at a fixed time is just a 
# constant, so $V^{ship} - K(t)$ is affine in X.




# ------------------------------------------------------------
# Exercise boundary
# ------------------------------------------------------------
{
time_grid <- seq(
  0,
  table_6_input$maturity,
  length.out = I + 1
)

exercise_boundary <- rep(NA_real_, I + 1)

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

# plot(
#   time_grid,
#   exercise_boundary,
#   type = "l",
#   xlab = "Time (years)",
#   ylab = "Freight rate (daily)",
#   main = "Critical Freight Rate Curve"
# )
plot(
  time_grid,
  exercise_boundary,
  type = "l",
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = "Critical Freight Rate Curve",
  xlim = c(0, 5),
  ylim = c(0, 45000),
  xaxs = "i",
  yaxs = "i",
  xaxt = "n",
  yaxt = "n"
)

axis(
  side = 1,
  at = 0:5
)

axis(
  side = 2,
  at = seq(0, 45000, by = 5000),
  las = 1
)
}



# Where the graph becomes positive.
positive_nodes <- which(exercise_boundary >= 0)

first_positive_row <- min(positive_nodes)

c(
  time = time_grid[first_positive_row],
  boundary = exercise_boundary[first_positive_row]
)


strike_at_mat / 1e6

ship_value_func(
  X = 20000,
  time = 0,
  scrap_time = 25,
  model_par = model_par
) / 1e6
