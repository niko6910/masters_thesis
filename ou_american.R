# ============================================================
# American T/C-POP under the OU model (Section 5)
# Figure 5.2 and Table 5.1 (American and European values)
# ============================================================

# source("finite_differences_functions.R")

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

source("ou_finite_differences.R")

library(beepr)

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
# Plot exercise boundaries
# ============================================================

source("american_plot_functions.R")



# ============================================================
# Define Figure 4 T/C rates
# ============================================================

fixed_rates <- c(
  19500,
  20000,
  22500,
  25000,
  30000
)


# ============================================================
# Run finite-difference models for all T/C rates
# ============================================================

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
      model_par = model_par,
      option_type = "American",
      I = 1800L,
      J = 10000L,
      tail_prob = 0.00001
    )

  }
)

names(fd_results) <- as.character(
  fixed_rates
)

beep(sound = 4)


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

fd_results[["30000"]]$exercise_boundary[1]


# ============================================================
# Preview exercise boundary plot
# ============================================================

graphics.off()

plot_exercise_boundaries(
  fd_results,
  ylim = c(0, 50000),
  title = "Critical freight rates under OU"
)


# ============================================================
# Save exercise boundary plot
# ============================================================

pdf(
  "figures/critical_freight_rate_curves.pdf",
  width = 8,
  height = 5,
  family = "Times"
)

plot_exercise_boundaries(
  fd_results,
  ylim = c(0, 50000),
  title = "Critical freight rates under OU"
)

dev.off()


# ============================================================
# Replication of Table 6
# ============================================================

fixed_rates <- c(
  19500,
  20000,
  22500,
  25000,
  30000
)

spot_rates <- c(
  2000,
  5000,
  10000,
  15000,
  20000,
  25000,
  30000
)


# ============================================================
# Run FD model once for each T/C rate
# ============================================================

fd_table6_results <- lapply(
  fixed_rates,
  function(rate) {

    tc_rate_func <- make_constant_tc_rate_func(
      fixed_rate = rate
    )

    finite_difference_tc_pop(
      tc_rate_func = tc_rate_func,
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par,
      option_type = "American",
      I = 1800L,
      J = 10000L,
      tail_prob = 0.00001
    )

  }
)

names(fd_table6_results) <- as.character(
  fixed_rates
)

beep(sound = 4)


# ============================================================
# Extract time-0 values for all spot rates
# ============================================================

table6_values <- sapply(
  fd_table6_results,
  function(result) {

    approx(
      x = result$X,
      y = result$value_matrix[1, ],
      xout = spot_rates
    )$y / 1e6

  }
)


# Add labels

rownames(table6_values) <- spot_rates
colnames(table6_values) <- fixed_rates


# Match L&G presentation

table6_values <- round(
  table6_values,
  digits = 3
)

print(table6_values)




# ============================================================
# European T/C-POP values for Table 6
# ============================================================

table_6_european_input <- table_6_input

table_6_european_input$spot_rate_0 <- spot_rates
table_6_european_input$strike <- strike_at_mat
table_6_european_input$previously_fixed_rate <- fixed_rates


# European purchase-option component

table_6_european_option <- make_table_4(
  model_par = model_par,
  table_input = table_6_european_input
)


# Time-charter component

table_6_european_swap <- make_table_2(
  model_par = model_par,
  table_input = table_6_european_input
)


# Total European T/C-POP value

table_6_european <- (
  table_6_european_option +
    table_6_european_swap[
      ,
      3:ncol(table_6_european_swap)
    ]
)


rownames(table_6_european) <- spot_rates
colnames(table_6_european) <- fixed_rates

table_6_european <- round(
  table_6_european,
  digits = 3
)

print(table_6_european)








# ============================================================
# Convergence test: American T/C-POP, refining the time grid
# ============================================================

conv_rate <- 20000                           # contracted T/C rate
conv_spot <- 10000                           # initial freight rate
conv_I    <- c(450L, 900L, 1800L, 3600L, 7200L)

conv_values <- sapply(
  conv_I,
  function(n_steps) {

    result <- finite_difference_tc_pop(
      tc_rate_func = make_constant_tc_rate_func(fixed_rate = conv_rate),
      strike_func = strike_func,
      table_input = table_6_input,
      model_par = model_par,
      option_type = "American",
      I = n_steps,
      J = 10000L,
      tail_prob = 0.00001
    )

    # Only keep the time-0 value, since value_matrix is large
    approx(
      x = result$X,
      y = result$value_matrix[1, ],
      xout = conv_spot
    )$y

  }
)

conv_change <- c(NA, diff(conv_values))

convergence_table <- data.frame(
  time_steps = conv_I,
  value_musd = sprintf("%.6f", conv_values / 1e6),
  change_usd = round(conv_change, 1),

  # Previous change / this change: about 2 means first order in dt
  ratio = round(c(NA, head(conv_change, -1) / tail(conv_change, -1)), 2)
)

print(convergence_table, row.names = FALSE)
