# ============================================================
# Replication of Table 8
# Løchte & De Giovanni
#
# Four separate tables:
#   1. Actual strike function - with extension options
#   2. Actual strike function - without extension options
#   3. Displaced strike function - with extension options
#   4. Displaced strike function - without extension options
# ============================================================


# ============================================================
# Load functions and packages
# ============================================================

source(
  "finite_differences_functions_optimized.R"
)

library(beepr)


# ============================================================
# Numerical settings
# ============================================================

I_table_8 <- 2880L

J_table_8 <- 10000L

tail_prob_table_8 <- 0.00001


# ============================================================
# Model parameters
# ============================================================

model_par <- list(

  # Constant risk-free interest rate
  r = 0.05,

  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 9000,

  # Speed of mean reversion
  kappa = 0.05,

  # Scrap value of the ship
  scrap_value = 1e6,

  # Freight-rate volatility
  sigma = 3000,

  # Crank-Nicolson weight
  alpha = 0.5

)


# ============================================================
# Case 2 contract input
# ============================================================
#
# spot_rate_0 is set to 9000 for construction of the
# finite-difference grid.
#
# The actual Table 8 spot rates are extracted afterwards from
# the complete time-0 value function C(X, 0).
# ============================================================

case_2_input <- list(

  spot_rate_0 = 9000,

  time = 0,

  maturity = 8,

  remaining_ship_life = 25,

  exercise_start_time = 3,

  extension_times = c(
    5,
    6,
    7
  )

)


# ============================================================
# Freight rates used in Table 8
# ============================================================

table_8_spot_rates <- c(
  2500,
  5000,
  7500,
  10000,
  12500,
  15000,
  17500,
  20000
)


# ============================================================
# USD/JPY exchange rates used in Table 8
# ============================================================

table_8_exchange_rates <- c(
  100,
  110,
  120
)


# ============================================================
# Time-charter payment function
# ============================================================

tc_rate_func <- function(t) {

  if (t < 1) {

    15000

  } else if (t < 2) {

    15000

  } else if (t < 3) {

    11000

  } else if (t < 4) {

    10000

  } else if (t < 5) {

    10000

  } else if (t < 6) {

    13000

  } else if (t < 7) {

    13500

  } else {

    14000

  }

}


# ============================================================
# Original contractual strike prices
# ============================================================
#
# Strike prices are given in JPY billion at:
#
# t = 3, 4, 5, 6, 7, 8
#
# Since they decline by the same amount every year,
# the strike-price function is linear.
# ============================================================

strike_times <- 3:8

strike_jpy <- c(
  2.70,
  2.57,
  2.44,
  2.31,
  2.18,
  2.05
) * 1e9


# ============================================================
# Displacement used by Løchte
# ============================================================
#
# For the displaced strike function, JPY 1.7 billion is added
# to every contractual purchase price.
# ============================================================

strike_displacement_jpy <- 1.7e9


# ============================================================
# Helper function:
# Construct Case 2 strike function
# ============================================================

make_case_2_strike_func <- function(
  usd_jpy,
  displaced = FALSE
) {

  # ----------------------------------------------------------
  # Select actual or displaced JPY strike prices
  # ----------------------------------------------------------

  if (displaced) {

    strike_jpy_use <- (
      strike_jpy +
        strike_displacement_jpy
    )

  } else {

    strike_jpy_use <- strike_jpy

  }


  # ----------------------------------------------------------
  # Convert JPY strikes into USD
  # ----------------------------------------------------------

  strike_usd_use <- (
    strike_jpy_use /
      usd_jpy
  )


  # ----------------------------------------------------------
  # First and final strike
  # ----------------------------------------------------------

  K_3 <- strike_usd_use[1]

  K_8 <- strike_usd_use[
    length(strike_usd_use)
  ]


  # ----------------------------------------------------------
  # Return linear strike-price function
  # ----------------------------------------------------------

  function(t) {

    K_3 +
      (K_8 - K_3) *
      (
        (t - 3) /
          (8 - 3)
      )

  }

}


# ============================================================
# Quick check of strike functions at USD/JPY = 110
# ============================================================

actual_strike_check <- make_case_2_strike_func(

  usd_jpy = 110,

  displaced = FALSE

)

displaced_strike_check <- make_case_2_strike_func(

  usd_jpy = 110,

  displaced = TRUE

)


cat(
  "\nActual strike function at USD/JPY = 110:\n"
)

cat(
  "K(3) =",
  round(
    actual_strike_check(3) / 1e6,
    3
  ),
  "million USD\n"
)

cat(
  "K(8) =",
  round(
    actual_strike_check(8) / 1e6,
    3
  ),
  "million USD\n"
)


cat(
  "\nDisplaced strike function at USD/JPY = 110:\n"
)

cat(
  "K(3) =",
  round(
    displaced_strike_check(3) / 1e6,
    3
  ),
  "million USD\n"
)

cat(
  "K(8) =",
  round(
    displaced_strike_check(8) / 1e6,
    3
  ),
  "million USD\n"
)


# ============================================================
# Helper function:
# Run one finite-difference case and extract Table 8 values
# ============================================================
#
# The finite-difference algorithm calculates C(X,t) over the
# entire freight-rate grid.
#
# Therefore, a separate finite-difference calculation is NOT
# required for every X(0) shown in Table 8.
#
# Instead, the time-0 value function C(X,0) is calculated once,
# and the Table 8 values are obtained by interpolation.
# ============================================================

run_table_8_case <- function(
  strike_func,
  with_extension = TRUE
) {

  # ----------------------------------------------------------
  # Create local copy of contract input
  # ----------------------------------------------------------

  input_case <- case_2_input


  # ----------------------------------------------------------
  # Remove extension/exit options when required
  # ----------------------------------------------------------

  if (!with_extension) {

    input_case$extension_times <- NULL

  }


  # ----------------------------------------------------------
  # Run finite-difference algorithm
  # ----------------------------------------------------------

  fd_result <- finite_difference_tc_pop(

    tc_rate_func = tc_rate_func,

    strike_func = strike_func,

    table_input = input_case,

    model_par = model_par,

    option_type = "American",

    I = I_table_8,

    J = J_table_8,

    tail_prob = tail_prob_table_8

  )


  # ----------------------------------------------------------
  # Check that the FD grid covers all Table 8 freight rates
  # ----------------------------------------------------------

  if (
    min(table_8_spot_rates) <
      min(fd_result$X) ||
      max(table_8_spot_rates) >
      max(fd_result$X)
  ) {

    stop(

      paste0(
        "The finite-difference grid does not cover all ",
        "Table 8 freight rates.\n",
        "Grid: ",
        round(min(fd_result$X), 2),
        " to ",
        round(max(fd_result$X), 2),
        "\n",
        "Required: ",
        min(table_8_spot_rates),
        " to ",
        max(table_8_spot_rates)
      )

    )

  }


  # ----------------------------------------------------------
  # Extract the time-0 contract values
  # ----------------------------------------------------------
  #
  # value_matrix[1, ] corresponds to t = 0.
  #
  # Linear interpolation is used because the exact Table 8
  # freight rates do not necessarily coincide with FD nodes.
  # ----------------------------------------------------------

  table_values <- approx(

    x = fd_result$X,

    y = fd_result$value_matrix[
      1,
    ],

    xout = table_8_spot_rates

  )$y


  # ----------------------------------------------------------
  # Convert from USD to USD millions
  # ----------------------------------------------------------

  table_values <- (
    table_values /
      1e6
  )


  # ----------------------------------------------------------
  # Remove large FD object before next run
  # ----------------------------------------------------------

  rm(fd_result)

  gc()


  # ----------------------------------------------------------
  # Return Table 8 values
  # ----------------------------------------------------------

  table_values

}


# ============================================================
# Initialize four Table 8 matrices
# ============================================================

table_8_actual_with_extension <- matrix(

  NA_real_,

  nrow = length(
    table_8_spot_rates
  ),

  ncol = length(
    table_8_exchange_rates
  )

)


table_8_actual_without_extension <- matrix(

  NA_real_,

  nrow = length(
    table_8_spot_rates
  ),

  ncol = length(
    table_8_exchange_rates
  )

)


table_8_displaced_with_extension <- matrix(

  NA_real_,

  nrow = length(
    table_8_spot_rates
  ),

  ncol = length(
    table_8_exchange_rates
  )

)


table_8_displaced_without_extension <- matrix(

  NA_real_,

  nrow = length(
    table_8_spot_rates
  ),

  ncol = length(
    table_8_exchange_rates
  )

)


# ============================================================
# Add row names
# ============================================================

rownames(
  table_8_actual_with_extension
) <- table_8_spot_rates

rownames(
  table_8_actual_without_extension
) <- table_8_spot_rates

rownames(
  table_8_displaced_with_extension
) <- table_8_spot_rates

rownames(
  table_8_displaced_without_extension
) <- table_8_spot_rates


# ============================================================
# Add column names
# ============================================================

colnames(
  table_8_actual_with_extension
) <- table_8_exchange_rates

colnames(
  table_8_actual_without_extension
) <- table_8_exchange_rates

colnames(
  table_8_displaced_with_extension
) <- table_8_exchange_rates

colnames(
  table_8_displaced_without_extension
) <- table_8_exchange_rates


# ============================================================
# Calculate Table 8
# ============================================================
#
# For each USD/JPY exchange rate:
#
#   1. Actual strike, with extension
#   2. Actual strike, without extension
#   3. Displaced strike, with extension
#   4. Displaced strike, without extension
#
# This gives:
#
# 3 exchange rates x 4 specifications = 12 FD runs.
# ============================================================

for (
  j in seq_along(
    table_8_exchange_rates
  )
) {

  usd_jpy <- table_8_exchange_rates[j]


  cat(
    "\n============================================================\n"
  )

  cat(
    "USD/JPY =",
    usd_jpy,
    "\n"
  )

  cat(
    "============================================================\n"
  )


  # ==========================================================
  # Actual strike function
  # ==========================================================

  actual_strike_func <- make_case_2_strike_func(

    usd_jpy = usd_jpy,

    displaced = FALSE

  )


  # ----------------------------------------------------------
  # Actual strike - WITH extension options
  # ----------------------------------------------------------

  cat(
    "\nRunning actual strike - WITH extensions...\n"
  )

  table_8_actual_with_extension[
    ,
    j
  ] <- run_table_8_case(

    strike_func = actual_strike_func,

    with_extension = TRUE

  )


  # ----------------------------------------------------------
  # Actual strike - WITHOUT extension options
  # ----------------------------------------------------------

  cat(
    "Running actual strike - WITHOUT extensions...\n"
  )

  table_8_actual_without_extension[
    ,
    j
  ] <- run_table_8_case(

    strike_func = actual_strike_func,

    with_extension = FALSE

  )


  # ==========================================================
  # Displaced strike function
  # ==========================================================

  displaced_strike_func <- make_case_2_strike_func(

    usd_jpy = usd_jpy,

    displaced = TRUE

  )


  # ----------------------------------------------------------
  # Displaced strike - WITH extension options
  # ----------------------------------------------------------

  cat(
    "Running displaced strike - WITH extensions...\n"
  )

  table_8_displaced_with_extension[
    ,
    j
  ] <- run_table_8_case(

    strike_func = displaced_strike_func,

    with_extension = TRUE

  )


  # ----------------------------------------------------------
  # Displaced strike - WITHOUT extension options
  # ----------------------------------------------------------

  cat(
    "Running displaced strike - WITHOUT extensions...\n"
  )

  table_8_displaced_without_extension[
    ,
    j
  ] <- run_table_8_case(

    strike_func = displaced_strike_func,

    with_extension = FALSE

  )

}


# ============================================================
# Round Table 8 values
# ============================================================
#
# Løchte reports contract values in millions with three
# decimal places.
# ============================================================

table_8_actual_with_extension <- round(

  table_8_actual_with_extension,

  3

)


table_8_actual_without_extension <- round(

  table_8_actual_without_extension,

  3

)


table_8_displaced_with_extension <- round(

  table_8_displaced_with_extension,

  3

)


table_8_displaced_without_extension <- round(

  table_8_displaced_without_extension,

  3

)


# ============================================================
# Print results
# ============================================================

cat(
  "\n\n",
  "============================================================\n",
  "TABLE 8 - ACTUAL STRIKE FUNCTION - WITH EXTENSIONS\n",
  "============================================================\n",
  sep = ""
)

print(
  table_8_actual_with_extension
)


cat(
  "\n\n",
  "============================================================\n",
  "TABLE 8 - ACTUAL STRIKE FUNCTION - WITHOUT EXTENSIONS\n",
  "============================================================\n",
  sep = ""
)

print(
  table_8_actual_without_extension
)


cat(
  "\n\n",
  "============================================================\n",
  "TABLE 8 - DISPLACED STRIKE FUNCTION - WITH EXTENSIONS\n",
  "============================================================\n",
  sep = ""
)

print(
  table_8_displaced_with_extension
)


cat(
  "\n\n",
  "============================================================\n",
  "TABLE 8 - DISPLACED STRIKE FUNCTION - WITHOUT EXTENSIONS\n",
  "============================================================\n",
  sep = ""
)

print(
  table_8_displaced_without_extension
)


# ============================================================
# Optional combined object
# ============================================================
#
# This makes it convenient to save or access all four tables
# later without changing the individual matrices above.
# ============================================================

table_8_results <- list(

  actual_with_extension =
    table_8_actual_with_extension,

  actual_without_extension =
    table_8_actual_without_extension,

  displaced_with_extension =
    table_8_displaced_with_extension,

  displaced_without_extension =
    table_8_displaced_without_extension

)


# ============================================================
# Finished
# ============================================================

beep(
  sound = 4
)