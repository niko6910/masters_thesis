# ============================================================
# Case 1: numerical checks behind Sections 10.3, 10.4 and
# Appendix app:case1_boundary
#
# Uses only existing functions from
#   finite_differences_functions_optimized.R  (finite_difference_tc_pop)
#   loechte_functions.R                       (ship_value_func, A_func,
#                                              V_flow_func, make_table_4)
#
# Sections:
#   0. Setup and helpers
#   1. Boundary experiment: 2 grids x 2 sign versions (Appendix)
#   2. European FD vs closed form (10.4, "second check")
#   3. Buy-at-t=5 value, lower bound and violations (10.3/10.4)
#   4. Constant Bermudan-European gap, eq:case1_gap (10.4)
#   5. Slope per USD 5,000 (10.4)
#   6. Exercise behaviour, original strikes (10.3)
#   7. Exercise behaviour, higher strikes (10.3)
#   8. Wide grid: where G_10 turns negative (10.3 footnote)
#
# Sections 1 and 8 are slow (many large FD runs). Set the flags
# below to FALSE to skip them.
# ============================================================

source("finite_differences_functions_optimized.R")

run_boundary_experiment <- TRUE
run_wide_grid_check     <- TRUE


# ============================================================
# 0. Setup and helpers
# ============================================================

model_par <- list(
  r = 0.05,
  theta_star = 20000,
  kappa = 0.25,
  scrap_value = 5e6,
  sigma = 5000,
  alpha = 0.5
)

days_in_year <- 360

table_7_spot_rates <- c(5000, 10000, 15000, 20000, 25000, 30000, 35000)
table_7_kappa      <- c(0.25, 0.50, 0.75, 1.00)

original_strikes <- c(61e6, 44e6, 24e6)
higher_strikes   <- c(92.5e6, 74e6, 60e6)

tc_rate_func <- function(t) {
  if (t < 5) {
    27450
  } else if (t < 10) {
    22600
  } else {
    19750
  }
}

# Published Table 7 in Jørgensen & De Giovanni (2010)
loechte_bermudan <- matrix(
  c(
    -5.029,  3.142,  6.186,  7.545,
     0.967,  6.415,  8.459,  9.528,
     6.964,  9.688, 10.710, 11.245,
    12.960, 12.960, 12.960, 12.960,
    18.957, 16.233, 15.209, 14.673,
    24.953, 19.503, 17.456, 16.380,
    30.947, 22.759, 19.603, 17.386
  ),
  nrow = 7, byrow = TRUE,
  dimnames = list(table_7_spot_rates, table_7_kappa)
)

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
  nrow = 7, byrow = TRUE,
  dimnames = list(table_7_spot_rates, table_7_kappa)
)

make_result_matrix <- function() {
  matrix(
    NA_real_,
    nrow = length(table_7_spot_rates),
    ncol = length(table_7_kappa),
    dimnames = list(table_7_spot_rates, table_7_kappa)
  )
}

# Contract input; grid always centred with X(0) = theta*
case_1_input <- function(exercise_times, exercise_strikes) {
  list(
    spot_rate_0 = model_par$theta_star,
    time = 0,
    maturity = 15,
    remaining_ship_life = 25,
    exercise_times = exercise_times,
    exercise_strikes = exercise_strikes
  )
}

# One FD run. Returns the full result only if keep_full = TRUE,
# otherwise only what is needed (the full matrices are large).
run_fd <- function(
  kappa,
  exercise_times = c(5, 10, 15),
  exercise_strikes = original_strikes,
  I = 1800L,
  J = 10000L,
  tail_prob = 1e-10,
  use_loechte_C3 = FALSE,
  X_min_override = NULL,
  X_max_override = NULL,
  keep_full = FALSE
) {

  mp <- model_par
  mp$kappa <- kappa

  res <- finite_difference_tc_pop(
    tc_rate_func = tc_rate_func,
    table_input = case_1_input(exercise_times, exercise_strikes),
    model_par = mp,
    option_type = "Bermudan",
    I = I,
    J = J,
    tail_prob = tail_prob,
    X_min_override = X_min_override,
    X_max_override = X_max_override,
    use_loechte_C3 = use_loechte_C3
  )

  if (keep_full) {
    return(res)
  }

  out <- list(
    X = res$X,
    value_t0 = res$value_matrix[1, ],
    x_min = res$x_min,
    x_max = res$x_max
  )

  rm(res)
  gc(verbose = FALSE)

  out
}

# Table 7 (Bermudan and European) for one numerical specification
make_table_7 <- function(I, J, tail_prob, use_loechte_C3) {

  bermudan <- make_result_matrix()
  european <- make_result_matrix()
  bounds <- matrix(
    NA_real_, nrow = 2, ncol = length(table_7_kappa),
    dimnames = list(c("x_min", "x_max"), table_7_kappa)
  )

  for (k in seq_along(table_7_kappa)) {

    fd_b <- run_fd(
      kappa = table_7_kappa[k],
      I = I, J = J, tail_prob = tail_prob,
      use_loechte_C3 = use_loechte_C3
    )
    bermudan[, k] <- approx(fd_b$X, fd_b$value_t0,
                            xout = table_7_spot_rates)$y / 1e6
    bounds[, k] <- c(fd_b$x_min, fd_b$x_max)

    fd_e <- run_fd(
      kappa = table_7_kappa[k],
      exercise_times = 15,
      exercise_strikes = 24e6,
      I = I, J = J, tail_prob = tail_prob,
      use_loechte_C3 = use_loechte_C3
    )
    european[, k] <- approx(fd_e$X, fd_e$value_t0,
                            xout = table_7_spot_rates)$y / 1e6
  }

  list(bermudan = bermudan, european = european, bounds = bounds)
}

# Closed-form European T/C-POP at t = 0 (USD millions), as in
# case_1_loechte.R: PV(floating) - PV(fixed) + European option
pv_fixed_tc <- days_in_year * (
  27450 * A_func(5, model_par$r) +
  exp(-model_par$r * 5)  * 22600 * A_func(5, model_par$r) +
  exp(-model_par$r * 10) * 19750 * A_func(5, model_par$r)
) / 1e6

european_closed_form <- function(X0, kappa) {

  mp <- model_par
  mp$kappa <- kappa

  option <- make_table_4(
    model_par = mp,
    table_input = list(
      spot_rate_0 = X0,
      time = 0,
      maturity = 15,
      remaining_ship_life = 25,
      strike = 24e6
    )
  )[, 1]

  pv_floating <- days_in_year * V_flow_func(
    X = X0, time = 0, maturity = 15,
    theta_star = mp$theta_star, kappa = mp$kappa, r = mp$r
  ) / 1e6

  pv_floating - pv_fixed_tc + option
}

# Value of buying the ship at t = 5 regardless of X (USD millions),
# eq:case1_buy_at_5
buy_at_5 <- function(X0, kappa, strike_5 = 61e6) {

  mp <- model_par
  mp$kappa <- kappa

  (
    ship_value_func(X = X0, time = 0, scrap_time = 25, model_par = mp) -
      days_in_year * 27450 * A_func(5, mp$r) -
      exp(-5 * mp$r) * strike_5
  ) / 1e6
}

# Zero crossings of y(x) by linear interpolation
zero_crossings <- function(x, y, x_range = range(x)) {

  keep <- x >= x_range[1] & x <= x_range[2]
  x <- x[keep]
  y <- y[keep]

  idx <- which(y[-length(y)] * y[-1] < 0)

  x[idx] - y[idx] * (x[idx + 1] - x[idx]) / (y[idx + 1] - y[idx])
}

# Row index of time t in the FD time grid
row_at <- function(result, t) {
  which.min(abs(result$time_grid - t))
}

# Net gain g - c at an exercise date (USD millions)
net_gain <- function(result, t) {
  i <- row_at(result, t)
  (result$exercise_matrix[i, ] - result$continuation_matrix[i, ]) / 1e6
}

r <- model_par$r


# ============================================================
# 1. Boundary experiment (Appendix app:case1_boundary)
# ============================================================

if (run_boundary_experiment) {

  specs <- list(
    main_correct   = list(I = 1800L, J = 10000L, p = 1e-10, C3 = FALSE),
    main_C3        = list(I = 1800L, J = 10000L, p = 1e-10, C3 = TRUE),
    coarse_correct = list(I = 1200L, J = 1000L,  p = 3e-7,  C3 = FALSE),
    coarse_C3      = list(I = 1200L, J = 1000L,  p = 3e-7,  C3 = TRUE)
  )

  tables <- lapply(specs, function(s) {
    make_table_7(I = s$I, J = s$J, tail_prob = s$p,
                 use_loechte_C3 = s$C3)
  })

  for (nm in names(tables)) {
    cat("\n====", nm, "====\n")
    cat("Grid bounds (USD/day):\n")
    print(round(tables[[nm]]$bounds))
    cat("Bermudan:\n")
    print(round(tables[[nm]]$bermudan, 3))
    cat("European:\n")
    print(round(tables[[nm]]$european, 3))
  }

  cat("\n--- Main grid: printed signs minus correct signs ---\n")
  print(round(tables$main_C3$bermudan - tables$main_correct$bermudan, 3))

  cat("\n--- Coarse grid + correct signs minus main grid ---\n")
  print(round(tables$coarse_correct$bermudan -
                tables$main_correct$bermudan, 3))
  print(round(tables$coarse_correct$european -
                tables$main_correct$european, 3))

  cat("\n--- Coarse grid + printed signs minus published ---\n")
  print(round(tables$coarse_C3$bermudan - loechte_bermudan, 3))
  print(round(tables$coarse_C3$european - loechte_european, 3))

  # Use the main table in the checks below
  table_7_bermudan <- tables$main_correct$bermudan
  table_7_european <- tables$main_correct$european

} else {

  # Main Table 7 as reported in the thesis
  table_7_bermudan <- matrix(
    c(
      -5.039,  3.133,  6.201,  7.808,
       0.958,  6.406,  8.451,  9.523,
       6.954,  9.678, 10.701, 11.237,
      12.951, 12.951, 12.951, 12.951,
      18.948, 16.224, 15.201, 14.665,
      24.945, 19.497, 17.451, 16.380,
      30.941, 22.769, 19.701, 18.094
    ),
    nrow = 7, byrow = TRUE,
    dimnames = list(table_7_spot_rates, table_7_kappa)
  )

  table_7_european <- matrix(
    c(
      -15.979, -7.807, -4.739, -3.132,
       -9.982, -4.534, -2.489, -1.417,
       -3.985, -1.261, -0.239,  0.297,
        2.011,  2.011,  2.011,  2.011,
        8.008,  5.284,  4.261,  3.726,
       14.005,  8.557,  6.511,  5.440,
       20.001, 11.829,  8.761,  7.154
    ),
    nrow = 7, byrow = TRUE,
    dimnames = list(table_7_spot_rates, table_7_kappa)
  )
}


# ============================================================
# 2. European FD vs closed form (10.4, second check)
# ============================================================

european_closed <- sapply(table_7_kappa, function(k) {
  european_closed_form(table_7_spot_rates, k)
})
dimnames(european_closed) <- list(table_7_spot_rates, table_7_kappa)

cat("\n====== 2. European: closed form ======\n")
print(round(european_closed, 3))

cat("\nOur European FD minus closed form:\n")
print(round(table_7_european - european_closed, 3))

cat("\nPublished European minus closed form:\n")
print(round(loechte_european - european_closed, 3))


# ============================================================
# 3. Buy-at-t=5 value and lower bound (10.3 / 10.4)
# ============================================================

table_7_buy_at_5 <- sapply(table_7_kappa, function(k) {
  buy_at_5(table_7_spot_rates, k)
})
dimnames(table_7_buy_at_5) <- list(table_7_spot_rates, table_7_kappa)

cat("\n====== 3. Value of buying at t = 5 ======\n")
print(round(table_7_buy_at_5, 3))

cat("\nOur Bermudan FD minus buy-at-t=5 (should be 0.000):\n")
print(round(table_7_bermudan - table_7_buy_at_5, 3))

cat("\nPublished Bermudan minus buy-at-t=5 (negative = below bound):\n")
print(round(loechte_bermudan - table_7_buy_at_5, 3))

cat("\nPublished entries below the bound:\n")
violations <- which(
  loechte_bermudan < round(table_7_buy_at_5, 3),
  arr.ind = TRUE
)
print(data.frame(
  X0 = table_7_spot_rates[violations[, "row"]],
  kappa = table_7_kappa[violations[, "col"]],
  published = loechte_bermudan[violations],
  bound = round(table_7_buy_at_5[violations], 3),
  shortfall = round(table_7_buy_at_5[violations] -
                      loechte_bermudan[violations], 3)
))


# ============================================================
# 4. Constant Bermudan-European gap, eq:case1_gap (10.4)
# ============================================================

gap_closed <- (
  days_in_year * A_func(5, r) *
    (22600 * exp(-5 * r) + 19750 * exp(-10 * r)) +
    exp(-15 * r) * 24e6 -
    exp(-5 * r) * 61e6
) / 1e6

cat("\n====== 4. Bermudan - European gap ======\n")
cat("Closed form, eq:case1_gap:", round(gap_closed, 5), "\n")
cat("From our table:\n")
print(round(table_7_bermudan - table_7_european, 3))


# ============================================================
# 5. Slope per USD 5,000 (10.4)
# ============================================================

slope_closed <- sapply(table_7_kappa, function(k) {
  days_in_year * 5000 * A_func(25, k + r) / 1e6
})
names(slope_closed) <- table_7_kappa

cat("\n====== 5. Increase per USD 5,000 in X(0) ======\n")
cat("Closed form N * 5000 * (1 - exp(-(kappa + r) 25)) / (kappa + r):\n")
print(round(slope_closed, 3))
cat("Differences in our table:\n")
print(round(apply(table_7_bermudan, 2, diff), 3))


# ============================================================
# 6. Exercise behaviour, original strikes, kappa = 0.25 (10.3)
# ============================================================

cat("\n====== 6. Exercise behaviour, original strikes ======\n")

mp_025 <- model_par

# t = 15: payoff g(x,15) is positive above this freight rate
threshold_15 <- uniroot(
  function(x) {
    ship_value_func(X = x, time = 15, scrap_time = 25,
                    model_par = mp_025) - 24e6
  },
  interval = c(-1e5, 1e5)
)$root
cat("t = 15: g(x,15) > 0 for x above", round(threshold_15), "\n")

# Q-probability of X(15) below the threshold
prob_below <- function(t0, x0) {
  tau <- 15 - t0
  m <- x0 * exp(-mp_025$kappa * tau) +
    mp_025$theta_star * (1 - exp(-mp_025$kappa * tau))
  s <- mp_025$sigma * sqrt((1 - exp(-2 * mp_025$kappa * tau)) /
                             (2 * mp_025$kappa))
  pnorm(threshold_15, mean = m, sd = s)
}
cat("P(X(15) < threshold | X(10) = 0)      =", signif(prob_below(10, 0), 3), "\n")
cat("P(X(15) < threshold | X(0) = 20,000)  =", signif(prob_below(0, 20000), 3), "\n")

# G_10 and G_5 in closed form, eq:case1_gain_10 and eq:case1_gain_5
G_10 <- (days_in_year * 19750 * A_func(5, r) +
           exp(-5 * r) * 24e6 - 44e6) / 1e6
G_5  <- (days_in_year * 22600 * A_func(5, r) +
           exp(-5 * r) * 44e6 - 61e6) / 1e6
cat("Closed form: G_10 =", round(G_10, 3), " G_5 =", round(G_5, 3), "\n")

# The same gains from the FD solution, over the plotted range
fd_orig <- run_fd(kappa = 0.25, keep_full = TRUE)

plot_range <- fd_orig$X >= 0 & fd_orig$X <= 40000
gain_10 <- net_gain(fd_orig, 10)
gain_5  <- net_gain(fd_orig, 5)

cat("FD G_10 on [0, 40,000]: min", round(min(gain_10[plot_range]), 3),
    " max", round(max(gain_10[plot_range]), 3), "\n")
cat("FD G_5  on [0, 40,000]: min", round(min(gain_5[plot_range]), 3),
    " max", round(max(gain_5[plot_range]), 3), "\n")

# t = 0 value crosses zero
cat("t = 0 value crosses zero at x =",
    round(zero_crossings(fd_orig$X, fd_orig$value_matrix[1, ],
                         c(0, 40000))), "\n")


#  R storage
rm(fd_orig)
gc(verbose = FALSE)


# ============================================================
# 7. Exercise behaviour, higher strikes, kappa = 0.25 (10.3)
# ============================================================

cat("\n====== 7. Exercise behaviour, higher strikes ======\n")

threshold_15_high <- uniroot(
  function(x) {
    ship_value_func(X = x, time = 15, scrap_time = 25,
                    model_par = mp_025) - 60e6
  },
  interval = c(-1e5, 1e5)
)$root
cat("t = 15: g(x,15) > 0 for x above", round(threshold_15_high), "\n")

fd_high <- run_fd(
  kappa = 0.25,
  exercise_strikes = higher_strikes,
  keep_full = TRUE
)

plot_range <- fd_high$X >= 0 & fd_high$X <= 40000
gain_10_high <- net_gain(fd_high, 10)
gain_5_high  <- net_gain(fd_high, 5)

cat("t = 10 net gain crosses zero at x =",
    round(zero_crossings(fd_high$X, gain_10_high, c(0, 40000))), "\n")
cat("t = 5 net gain on [0, 40,000]: min",
    round(min(gain_5_high[plot_range]), 3),
    " max", round(max(gain_5_high[plot_range]), 3), "\n")

# t = 0 value equals buy-at-t=5 with K(5) = 92.5 million
check_x <- c(0, 10000, 20000, 30000, 40000)
cat("t = 0 value, FD vs buy at t = 5 with K(5) = 92.5m:\n")
print(round(data.frame(
  X0 = check_x,
  FD = approx(fd_high$X, fd_high$value_matrix[1, ],
              xout = check_x)$y / 1e6,
  buy_at_5 = buy_at_5(check_x, 0.25, strike_5 = 92.5e6)
), 3))

rm(fd_high)
gc(verbose = FALSE)


# ============================================================
# 8. Wide grid: where does G_10 turn negative? (10.3 footnote)
# ============================================================
#
# The main grid only goes down to about -25,000 for kappa = 0.25,
# so we override the bounds. I = 600 keeps t = 5, 10, 15 on the
# time grid (step 0.025) and keeps memory use moderate.
# ============================================================

if (run_wide_grid_check) {

  cat("\n====== 8. Wide grid, original strikes ======\n")

  fd_wide <- run_fd(
    kappa = 0.25,
    I = 600L,
    J = 6000L,
    X_min_override = -400000,
    X_max_override = 200000,
    keep_full = TRUE
  )

  gain_10_wide <- net_gain(fd_wide, 10)
  gain_5_wide  <- net_gain(fd_wide, 5)

  cat("G_10 crosses zero at x =",
      round(zero_crossings(fd_wide$X, gain_10_wide, c(-350000, 150000))),
      "\n")
  cat("G_5 zero crossings in [-350,000, 150,000]:",
      length(zero_crossings(fd_wide$X, gain_5_wide, c(-350000, 150000))),
      "\n")

  check_x <- c(-100000, -50000, -30000, -20000, -11300, 0, 20000)
  print(round(data.frame(
    x = check_x,
    G_10 = approx(fd_wide$X, gain_10_wide, xout = check_x)$y,
    G_5  = approx(fd_wide$X, gain_5_wide,  xout = check_x)$y
  ), 4))

  rm(fd_wide)
  gc(verbose = FALSE)
}
