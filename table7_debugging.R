# ============================================================
# Løchte Table 7 European "implied" spot rates
# ============================================================

# ============================================================
# Løchte Table 7 European values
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

rownames(loechte_european) <- table_7_spot_rates
colnames(loechte_european) <- table_7_kappa

european_tc_pop_value <- function(X0, kappa_value) {

  model_par_k <- model_par
  model_par_k$kappa <- kappa_value

  european_input <- list(
    spot_rate_0 = X0,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    remaining_ship_life =
      case_1_input$remaining_ship_life,
    strike =
      case_1_input$exercise_strikes[
        length(case_1_input$exercise_strikes)
      ]
  )

  european_option <- make_table_4(
    model_par = model_par_k,
    table_input = european_input
  )[1, 1]

  pv_floating <- days_in_year * V_flow_func(
    X = X0,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    theta_star = model_par_k$theta_star,
    kappa = model_par_k$kappa,
    r = model_par_k$r
  ) / 1e6

  pv_floating -
    pv_fixed_tc +
    european_option
}

# Inverting:

implied_spot_rates <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

rownames(implied_spot_rates) <- table_7_spot_rates
colnames(implied_spot_rates) <- table_7_kappa


for (k in seq_along(table_7_kappa)) {

  current_kappa <- table_7_kappa[k]

  for (i in seq_along(table_7_spot_rates)) {

    target_value <- loechte_european[i, k]

    root <- uniroot(
      function(X0) {
        european_tc_pop_value(
          X0 = X0,
          kappa_value = current_kappa
        ) - target_value
      },
      interval = c(-10000, 50000)
    )

    implied_spot_rates[i, k] <- root$root
  }
}

print(round(implied_spot_rates, 1))






source("finite_differences_functions_optimized.R") 

library(beepr)


# ============================================================
# Model parameters
# ============================================================

model_par <- list(

  r = 0.05,

  theta_star = 20000,

  kappa = 0.25,

  scrap_value = 5e6,

  sigma = 5000,

  alpha = 0.5

)


# ============================================================
# Case 1 contract input
# ============================================================

case_1_input <- list(

  # Current spot freight rate
  spot_rate_0 = 20000,

  # Current time
  time = 0,

  # Final purchase-option maturity
  maturity = 15,

  # End of economic ship life
  remaining_ship_life = 25,

  # Bermudan purchase opportunities
  exercise_times = c(
    5,
    10,
    15
  ),

  # Corresponding purchase prices
  exercise_strikes = c(
    61e6,
    44e6,
    24e6
  )

)



# ============================================================
# Contracted T/C rate
# ============================================================


tc_rate_func <- function(t) {

  if (t < 5) {

    return(27450)

  } else if (t < 10) {

    return(22600)

  } else {

    return(19750)

  }

}



# ============================================================
# Replication of Table 7
# ============================================================

table_7_spot_rates <- c(
  5000,
  10000,
  15000,
  20000,
  25000,
  30000,
  35000
)

table_7_kappa <- c(
  0.25,
  0.50,
  0.75,
  1.00
)


# ============================================================
# Empty result matrices
# ============================================================

table_7_bermudan <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

table_7_european <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)


rownames(table_7_bermudan) <- table_7_spot_rates
colnames(table_7_bermudan) <- table_7_kappa

rownames(table_7_european) <- table_7_spot_rates
colnames(table_7_european) <- table_7_kappa


# ============================================================
# Present value of the fixed charter payments
# ============================================================
#
# Year 1-5:   27,450
# Year 6-10:  22,600
# Year 11-15: 19,750
# ============================================================

days_in_year <- 360

pv_fixed_tc <- days_in_year * (

  27450 *
    A_func(
      5,
      model_par$r
    ) +

  exp(
    -model_par$r * 5
  ) *
    22600 *
    A_func(
      5,
      model_par$r
    ) +

  exp(
    -model_par$r * 10
  ) *
    19750 *
    A_func(
      5,
      model_par$r
    )

) / 1e6

table_7_X_used <- matrix(
  NA_real_,
  nrow = length(table_7_spot_rates),
  ncol = length(table_7_kappa)
)

rownames(table_7_X_used) <- table_7_spot_rates
colnames(table_7_X_used) <- table_7_kappa


# ============================================================
# Run once for each value of kappa
# ============================================================

for (k in seq_along(table_7_kappa)) {

  current_kappa <- table_7_kappa[k]


  # ----------------------------------------------------------
  # Change only kappa
  # ----------------------------------------------------------

  model_par_k <- model_par

  model_par_k$kappa <- current_kappa


  # ----------------------------------------------------------
  # Keep X(0) = theta* for construction of the FD grid
  # ----------------------------------------------------------

  table_input_k <- case_1_input

  table_input_k$spot_rate_0 <- 20000


  # ==========================================================
  # Bermudan T/C-POP
  # ==========================================================

  fd_result <- finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    table_input = table_input_k,
    model_par = model_par_k,
    option_type = "Bermudan",
    I = 1800L,
    J = 10000L,
    tail_prob = 0.0000025
  )
  # beep(sound = 4)

  # # Make sure all Table 7 freight rates lie inside the grid

  # if (
  #   min(fd_result$X) > min(table_7_spot_rates) ||
  #     max(fd_result$X) < max(table_7_spot_rates)
  # ) {

  #   stop(
  #     paste0(
  #       "FD grid does not cover all Table 7 spot rates for kappa = ",
  #       current_kappa
  #     )
  #   )

  # }


  # ----------------------------------------------------------
  # Extract C(X,0) at the Table 7 spot freight rates
  # ----------------------------------------------------------

  table_7_bermudan[, k] <- approx(
    x = fd_result$X,
    y = fd_result$value_matrix[1, ],
    xout = table_7_spot_rates
  )$y / 1e6

  # # ----------------------------------------------------------
  # # Find the nearest grid points to the Table 7 spot freight rates
  # # ----------------------------------------------------------

  # nearest_idx <- sapply(
  #   table_7_spot_rates,
  #   function(x_target) {
  #     which.min(
  #       abs(fd_result$X - x_target)
  #     )
  #   }
  # )

  # table_7_bermudan[, k] <- (
  #   fd_result$value_matrix[
  #     1,
  #     nearest_idx
  #   ] / 1e6
  # )

  # table_7_X_used[, k] <- fd_result$X[
  #   nearest_idx
  # ]

  # ==========================================================
  # European T/C-POP
  # ==========================================================
  #
  # Same contract, except purchase is only possible at t = 15.
  # ==========================================================

  european_input <- list(

    spot_rate_0 = table_7_spot_rates,

    time = case_1_input$time,

    maturity = case_1_input$maturity,

    remaining_ship_life =
      case_1_input$remaining_ship_life,

    strike =
      case_1_input$exercise_strikes[
        length(case_1_input$exercise_strikes)
      ]

  )


  # ----------------------------------------------------------
  # European purchase-option component
  # ----------------------------------------------------------

  european_option <- make_table_4(
    model_par = model_par_k,
    table_input = european_input
  )[, 1]


  # ----------------------------------------------------------
  # Value of receiving the floating freight rate
  # ----------------------------------------------------------

  pv_floating <- days_in_year * V_flow_func(
    X = table_7_spot_rates,
    time = case_1_input$time,
    maturity = case_1_input$maturity,
    theta_star = model_par_k$theta_star,
    kappa = model_par_k$kappa,
    r = model_par_k$r
  ) / 1e6


  # ----------------------------------------------------------
  # European total contract value
  # ----------------------------------------------------------

  table_7_european[, k] <- (
    pv_floating -
      pv_fixed_tc +
      european_option
  )


  # fd_result is very large, so remove it before next kappa

  rm(fd_result)

  gc()

}
beep(sound = 4)

# ============================================================
# Round results
# ============================================================

table_7_bermudan <- round(
  table_7_bermudan,
  digits = 3
)

table_7_european <- round(
  table_7_european,
  digits = 3
)

# print(table_7_X_used)

print(table_7_bermudan)

print(table_7_european)