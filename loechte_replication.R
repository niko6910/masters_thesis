# ============================================================
# Løchte & De Giovanni replication setup
# Reproducing Table 1
# ============================================================


# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

# Continuous-time annuity factor
A_func <- function(tau, delta) {
  (1 - exp(-tau * delta)) / delta
}


# Value of receiving the floating spot freight rate continuously
# from time t until maturity T
V_flow_func <- function(X,
                        time,
                        maturity,
                        theta_star,
                        kappa,
                        r) {
  
  time_to_mat <- maturity - time
  
  value <- (
    (X - theta_star) * A_func(time_to_mat, r + kappa) +
      theta_star * A_func(time_to_mat, r)
  )
  
  value
}


# Fair fixed time-charter rate
# Equation (13) obtained by setting the fixed-leg value equal
# to the floating freight-rate value
fair_tc_rate_func <- function(X,
                              time,
                              maturity,
                              theta_star,
                              kappa,
                              r) {
  
  floating_value <- V_flow_func(
    X = X,
    time = time,
    maturity = maturity,
    theta_star = theta_star,
    kappa = kappa,
    r = r
  )
  
  fixed_rate <- floating_value /
    A_func(maturity - time, r)
  
  fixed_rate
}


# ------------------------------------------------------------
# Table 1 replication function
# ------------------------------------------------------------

make_table_1 <- function(model_par, table_input) {
  
  # Empty result matrix
  out <- matrix(
    NA_real_,
    nrow = length(model_par$kappa),
    ncol = length(table_input$spot_rate_0)
  )
  
  # Calculate fair T/C rate for every combination
  # of kappa and current spot freight rate
  for (i in seq_along(model_par$kappa)) {
    
    for (j in seq_along(table_input$spot_rate_0)) {
      
      out[i, j] <- fair_tc_rate_func(
        X = table_input$spot_rate_0[j],
        time = table_input$time,
        maturity = table_input$maturity,
        theta_star = model_par$theta_star,
        kappa = model_par$kappa[i],
        r = model_par$r
      )
    }
  }
  
  # Add labels matching the structure of Table 1
  rownames(out) <- model_par$kappa
  colnames(out) <- table_input$spot_rate_0
  
  out
}


# ------------------------------------------------------------
# Model parameters
# ------------------------------------------------------------

model_par <- list(
  
  # Constant risk-free interest rate
  r = 0.05,
  
  # Risk-neutral long-run mean freight rate
  # Daily USD
  theta_star = 20000,
  
  # Speed of mean reversion
  kappa = c(
    0.10,
    0.25,
    0.50,
    1.00,
    2.00,
    5.00,
    10.00
  )
)


# ------------------------------------------------------------
# Table 1 inputs
# ------------------------------------------------------------

table_1_input <- list(
  
  # Current daily spot freight rates
  spot_rate_0 = c(
    5000,
    10000,
    15000,
    20000,
    25000,
    30000,
    35000,
    40000
  ),
  
  # Current time
  time = 0,
  
  # 5-year time charter
  maturity = 5
)


# ------------------------------------------------------------
# Reproduce Table 1
# ------------------------------------------------------------

table_1 <- make_table_1(
  model_par = model_par,
  table_input = table_1_input
)

# Løchte reports whole daily USD values
table_1 <- round(table_1)

print(table_1)