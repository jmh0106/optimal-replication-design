# All monetary inputs use KRW 10,000. n always means independent units per arm.
B0 <- 600
cost_unit <- 10
cost_read <- 1
rho0 <- 0.20
grid_rho <- (10:90)/100
fine_rho <- (100:900)/1000
S <- 5
alpha <- 0.05
effect <- 1
M <- 50000L
seeds <- c(normal = 320703L, historical = 320704L, heavy = 320705L,
           raw_audit = 320706L, illustration = 320707L)
save_csv <- function(x, key) {
  utils::write.csv(x, paste0("results/", key, ".csv"), row.names = FALSE, na = "")
}
save_csv(data.frame(step = names(seeds), seed = unname(seeds)), "seeds")
# Stable tie breaking always favors fewer readings.
first_high <- function(x) which(x >= max(x) - 1e-12)[1]
first_low <- function(x) which(x <= min(x) + 1e-12)[1]
designs <- function(budget = B0, cu = cost_unit, cr = cost_read) {
  mmax <- floor((budget/4 - cu)/cr)
  stopifnot(mmax >= 1, cu > 0, cr > 0)
  m <- seq_len(mmax)
  n <- floor(budget / (2*(cu + cr*m)))
  cost <- 2*n*(cu + cr*m)
  stopifnot(all(n >= 2), all(cost <= budget), all(2*(n+1)*(cu+cr*m) > budget))
  data.frame(m, n, total_units = 2*n, total_readings = 2*n*m, cost, left = budget-cost)
}
v_mean <- function(m, rho) S * (rho + (1-rho)/m)
exact_power <- function(n, m, rho, delta = effect) {
  df <- 2*n - 2
  threshold <- qt(1-alpha/2, df)
  ncp <- delta * sqrt(n / (2*v_mean(m, rho)))
  # Include both tails. Symmetry avoids subtracting the upper tail from one.
  pt(-threshold, df = df, ncp = ncp) + pt(-threshold, df = df, ncp = -ncp)
}
power_matrix <- function(d, rhos, delta = effect) {
  # The matrix has a row per affordable design and a column per ICC.
  matrix(exact_power(rep(d$n, times = length(rhos)), rep(d$m, times = length(rhos)),
                     rep(rhos, each = nrow(d)), delta), nrow = nrow(d))
}
continuous_m <- function(rho, cu = cost_unit, cr = cost_read) sqrt(cu * (1-rho) / (cr * rho))
nominal_m <- function(d, rho = rho0, delta = effect) {
  d$m[first_high(exact_power(d$n, d$m, rho, delta))]
}
# Maximal regret bounds hold at every ICC, even where the optimal m changes.
compare_plans <- function(d, rhos, delta = effect) {
  p <- power_matrix(d, rhos, delta)
  stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1), length(rhos) >= 2,
            all(diff(rhos) > 0), all(p[, -1] <= p[, -ncol(p)] + 1e-10))
  oracle_idx <- apply(p, 2, first_high)
  opt <- apply(p, 2, max)
  regret <- -sweep(p, 2, opt, "-")
  lower <- apply(regret, 1, max)
  upper <- apply(-sweep(p[, -1, drop = FALSE], 2, opt[-length(opt)], "-"), 1, max)
  imin <- first_low(lower)
  imax <- first_high(p[, ncol(p)])
  ic <- first_high(exact_power(d$n, d$m, rho0, delta))
  competitor <- min(lower[-imin])
  stopifnot(all(upper + 1e-10 >= lower))
  choices <- data.frame(nominal_m = d$m[ic], minimax_m = d$m[imin], maximin_m = d$m[imax],
                        nominal_max_loss = lower[ic], minimax_max_loss = lower[imin],
                        maximin_max_loss = lower[imax], nominal_power = exact_power(d$n[ic], d$m[ic], rho0, delta),
                        minimax_at_nominal = exact_power(d$n[imin], d$m[imin], rho0, delta),
                        minimax_upper = upper[imin], runner_up_lower = competitor,
                        certified = upper[imin] < competitor - 1e-12)
  list(p = p, idx = oracle_idx, opt = opt, regret = regret, lower = lower, upper = upper,
       choices = choices)
}
