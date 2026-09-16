# ============================================================
# Run finite-difference examples from Løchte & De Giovanni
# ============================================================

source("finite_differences_functions.R")


# ============================================================
# Model parameters
# ============================================================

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

  # Freight-rate volatility
  sigma = 5000,

  # Crank-Nicolson weight
  alpha = 0.5

)


# ============================================================
# Table 6 / Figure 4 input
# ============================================================

table_6_input <- list(

  # Current daily spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # Maturity of purchase option
  maturity = 5,

  # Scrap date / remaining economic life of ship
  remaining_ship_life = 25,

  # Strike price at time 0
  strike_at_0 = 102e6

)


# ============================================================
# Strike structure
# ============================================================

# In Løchte's Figure 4 / Table 6 example, the strike at maturity
# is set equal to the expected ship value at maturity in the
# baseline case.

strike_at_mat <- ship_value_func(
  X = table_6_input$spot_rate_0,
  time = table_6_input$maturity,
  scrap_time = table_6_input$remaining_ship_life,
  model_par = model_par
)


# Create linear strike function K(t)

strike_func <- make_linear_strike_func(
  strike_at_0 = table_6_input$strike_at_0,
  strike_at_mat = strike_at_mat,
  maturity = table_6_input$maturity
)


# ============================================================
# Run one contract first
# ============================================================

# Constant contractual T/C rate of USD 25,000/day

tc_rate_func_25000 <- make_constant_tc_rate_func(
  fixed_rate = 25000
)


fd_25000 <- finite_difference_tc_pop(
  tc_rate_func = tc_rate_func_25000,
  strike_func = strike_func,
  table_input = table_6_input,
  model_par = model_par
)


# ============================================================
# Basic checks for one contract
# ============================================================

# Terminal condition

terminal_expected <- pmax(
  fd_25000$exercise_matrix[
    nrow(fd_25000$exercise_matrix),
  ],
  0
)

max(
  abs(
    fd_25000$value_matrix[
      nrow(fd_25000$value_matrix),
    ] -
      terminal_expected
  )
)


stopifnot(
  all.equal(
    fd_25000$value_matrix[
      nrow(fd_25000$value_matrix),
    ],
    terminal_expected
  )
)


# ------------------------------------------------------------
# American max condition
# ------------------------------------------------------------

min(
  fd_25000$value_matrix[
    -nrow(fd_25000$value_matrix),
  ] -
    fd_25000$continuation_matrix[
      -nrow(fd_25000$continuation_matrix),
    ],
  na.rm = TRUE
)


min(
  fd_25000$value_matrix[
    -nrow(fd_25000$value_matrix),
  ] -
    fd_25000$exercise_matrix[
      -nrow(fd_25000$exercise_matrix),
    ],
  na.rm = TRUE
)


# ------------------------------------------------------------
# Exercise indicator
# ------------------------------------------------------------

indicator_check <- (
  fd_25000$exercise_matrix <
    Inf
)

indicator_check[
  -nrow(indicator_check),
] <- (
  fd_25000$exercise_matrix[
    -nrow(fd_25000$exercise_matrix),
  ] >
    fd_25000$continuation_matrix[
      -nrow(fd_25000$continuation_matrix),
    ]
)

all(
  fd_25000$exercise_indicator[
    -nrow(fd_25000$exercise_indicator),
  ] ==
    indicator_check[
      -nrow(indicator_check),
    ],
  na.rm = TRUE
)


# ------------------------------------------------------------
# Monotonicity in freight rate
# ------------------------------------------------------------

all(
  diff(
    fd_25000$value_matrix[1, ]
  ) >= -1e-6
)


check_rows <- c(
  1,
  round(nrow(fd_25000$value_matrix) / 4),
  round(nrow(fd_25000$value_matrix) / 2),
  round(3 * nrow(fd_25000$value_matrix) / 4),
  nrow(fd_25000$value_matrix) - 1
)


sapply(
  check_rows,
  function(row) {

    all(
      diff(
        fd_25000$value_matrix[row, ]
      ) >= -1e-6
    )

  }
)


# ============================================================
# Plot continuation, exercise and contract value at time 0
# ============================================================

{
plot(
  fd_25000$X,
  fd_25000$continuation_matrix[1, ],
  type = "l",
  xlab = "Freight rate",
  ylab = "Value"
)

lines(
  fd_25000$X,
  fd_25000$exercise_matrix[1, ],
  lty = 2
)

lines(
  fd_25000$X,
  fd_25000$value_matrix[1, ],
  lty = 3
)

legend(
  "topleft",
  legend = c(
    "Continuation",
    "Exercise",
    "Contract value"
  ),
  lty = c(
    1,
    2,
    3
  )
)
}

# ============================================================
# Plot exercise boundary for one contract
# ============================================================
{
plot(
  fd_25000$time_grid,
  fd_25000$exercise_boundary,
  type = "l",
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = "Critical Freight Rate Curve",
  xlim = c(
    0,
    table_6_input$maturity
  ),
  ylim = c(
    0,
    45000
  ),
  xaxs = "i",
  yaxs = "i",
  xaxt = "n",
  yaxt = "n"
)

axis(
  side = 1,
  at = 0:table_6_input$maturity
)

axis(
  side = 2,
  at = seq(
    0,
    45000,
    by = 5000
  ),
  las = 1
)
}

# ============================================================
# Run all Figure 4 contracts
# ============================================================

fixed_rates <- c(
  19500,
  20000,
  22500,
  25000
)


fd_results <- lapply(
  fixed_rates,
  function(rate) {

    tc_rate_func <- make_constant_tc_rate_func(
      fixed_rate = rate
    )

    finite_difference_tc_pop(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par
    )

  }
)


names(fd_results) <- as.character(
  fixed_rates
)


# ============================================================
# Plot Figure 4-style exercise boundaries
# ============================================================

plot(
  fd_results[["19500"]]$time_grid,
  fd_results[["19500"]]$exercise_boundary,
  type = "l",
  xlab = "Time (years)",
  ylab = "Freight rate (daily)",
  main = "Critical Freight Rate Curves for Pure American T/C-POP",
  xlim = c(
    0,
    table_6_input$maturity
  ),
  ylim = c(
    0,
    45000
  ),
  xaxs = "i",
  yaxs = "i",
  xaxt = "n",
  yaxt = "n"
)

lines(
  fd_results[["20000"]]$time_grid,
  fd_results[["20000"]]$exercise_boundary,
  lty = 2
)

lines(
  fd_results[["22500"]]$time_grid,
  fd_results[["22500"]]$exercise_boundary,
  lty = 3
)

lines(
  fd_results[["25000"]]$time_grid,
  fd_results[["25000"]]$exercise_boundary,
  lty = 4
)

axis(
  side = 1,
  at = 0:table_6_input$maturity
)

axis(
  side = 2,
  at = seq(
    0,
    45000,
    by = 5000
  ),
  las = 1
)

legend(
  "topright",
  legend = c(
    "TC Rate 19500",
    "TC Rate 20000",
    "TC Rate 22500",
    "TC Rate 25000"
  ),
  lty = 1:4
)


# ============================================================
# Inspect selected outputs
# ============================================================

strike_at_mat / 1e6


ship_value_func(
  X = table_6_input$spot_rate_0,
  time = table_6_input$time,
  scrap_time = table_6_input$remaining_ship_life,
  model_par = model_par
) / 1e6


fd_results[["19500"]]$exercise_boundary[1]

fd_results[["20000"]]$exercise_boundary[1]

fd_results[["22500"]]$exercise_boundary[1]

fd_results[["25000"]]$exercise_boundary[1]