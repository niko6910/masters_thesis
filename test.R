# ============================================================
# Hard-coded European T/C-POP
# kappa = 1
# X(0)  = 35,000
# ============================================================

source("loechte_functions.R")


# ============================================================
# Model parameters
# ============================================================

r <- 0.05

theta_star <- 20000

kappa <- 1

sigma <- 5000

scrap_value <- 5e6

days_in_year <- 360


# ============================================================
# Contract parameters
# ============================================================

X0 <- 35000

t <- 0

T <- 15

ship_life <- 25

strike <- 24e6


# ============================================================
# 1. Floating freight-rate value
# ============================================================

floating_value <- days_in_year * (

  (X0 - theta_star) *
    A_func(
      T - t,
      r + kappa
    ) +

  theta_star *
    A_func(
      T - t,
      r
    )

)

floating_value_m <- floating_value / 1e6


# ============================================================
# 2. Fixed T/C payments
# ============================================================

fixed_tc_value <- days_in_year * (

  # Years 0-5
  27450 *
    A_func(
      5,
      r
    ) +

  # Years 5-10
  exp(-r * 5) *
    22600 *
    A_func(
      5,
      r
    ) +

  # Years 10-15
  exp(-r * 10) *
    19750 *
    A_func(
      5,
      r
    )

)

fixed_tc_value_m <- fixed_tc_value / 1e6


# ============================================================
# 3. European purchase option
# ============================================================

# Annualize freight-rate quantities

X0_ann <- days_in_year * X0

theta_ann <- days_in_year * theta_star

sigma_ann <- days_in_year * sigma


# ------------------------------------------------------------
# Conditional mean of X(T)
# ------------------------------------------------------------

m_0_T <- (
  X0_ann *
    exp(
      -kappa * (T - t)
    ) +

  theta_ann *
    (
      1 -
        exp(
          -kappa * (T - t)
        )
    )
)


# ------------------------------------------------------------
# Conditional variance of X(T)
# ------------------------------------------------------------

nu_0_T <- (
  sigma_ann^2 /
    (2 * kappa) *
    (
      1 -
        exp(
          -2 * kappa * (T - t)
        )
    )
)


# ------------------------------------------------------------
# Remaining ship life after option maturity
# ------------------------------------------------------------

remaining_life_at_T <- (
  ship_life - T
)


# ------------------------------------------------------------
# Transformed strike K_bar
# ------------------------------------------------------------

K_bar <- (

  strike +

  theta_ann *
    (
      A_func(
        remaining_life_at_T,
        r + kappa
      ) -

      A_func(
        remaining_life_at_T,
        r
      )
    ) -

  exp(
    -r * remaining_life_at_T
  ) *
    scrap_value

) /

  A_func(
    remaining_life_at_T,
    r + kappa
  )


# ------------------------------------------------------------
# zeta
# ------------------------------------------------------------

zeta <- (
  m_0_T -
    K_bar
) / sqrt(
  nu_0_T
)


# ------------------------------------------------------------
# European purchase-option value
# ------------------------------------------------------------

european_option <- (

  exp(
    -r * (T - t)
  ) *

  A_func(
    remaining_life_at_T,
    r + kappa
  ) *

  sqrt(
    nu_0_T
  ) *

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

european_option_m <- european_option / 1e6


# ============================================================
# 4. Total European T/C-POP value
# ============================================================

tc_pop_value <- (
  floating_value -
    fixed_tc_value +
    european_option
)

tc_pop_value_m <- tc_pop_value / 1e6


# ============================================================
# Print everything
# ============================================================

cat(
  "\nFloating freight value:",
  floating_value_m,
  "million USD\n"
)

cat(
  "Fixed T/C value:",
  fixed_tc_value_m,
  "million USD\n"
)

cat(
  "European purchase option:",
  european_option_m,
  "million USD\n"
)

cat(
  "European T/C-POP value:",
  tc_pop_value_m,
  "million USD\n"
)


# ============================================================
# Diagnostics
# ============================================================

cat(
  "\nConditional mean X(T):",
  m_0_T / days_in_year,
  "USD/day\n"
)

cat(
  "Conditional SD X(T):",
  sqrt(nu_0_T) / days_in_year,
  "USD/day\n"
)

cat(
  "K_bar:",
  K_bar,
  "\n"
)

cat(
  "zeta:",
  zeta,
  "\n"
)