# Standalone numerical audit. Run with Rscript --vanilla independent_check.R
# No project inputs, add-on packages, random draws or output files are needed.
# n is the number of independent units PER ARM. m is readings per unit.
# The cost of all observations is 2*n*(10 + m) in units of KRW 10,000.
# Marginal variance is fixed at 5, mean difference 1, two-sided size 0.05.

local({
  rho <- (100:900) / 1000
  power_mean <- function(n, m, r) {
    stats::power.t.test(n = n, delta = 1, sd = sqrt(5 * (r + (1-r)/m)),
                        sig.level = 0.05, type = "two.sample",
                        alternative = "two.sided", strict = TRUE)$power
  }

  # Independent of noncentral t evaluation. Conditional on the pooled variance
  # ratio v = chi-square(df)/df, the standardized contrast is normal.
  quadrature <- function(n, m, r, delta = 1) {
    df <- 2*n - 2
    shift <- delta * sqrt(n*m / (10 * (1 + (m-1)*r)))
    critical <- qt(0.975, df)
    integrate(function(v) {
      cutoff <- critical * sqrt(v)
      df * dchisq(v*df, df) * (pnorm(-cutoff-shift) + pnorm(shift-cutoff))
    }, 0, Inf, rel.tol = 1e-10)$value
  }

  # Independent null-size check for the pooled t test on all readings.
  # Rescale by the variance along unit means. Independent chi-squares with
  # 1, b and w degrees of freedom give rejection iff X1 - a*Xb - a*q*Xw > 0.
  # Integrate its characteristic function using Gil-Pelaez inversion at 0.
  # J. Gil-Pelaez (1951), https://doi.org/10.1093/biomet/38.3-4.481
  naive_size <- function(n, m, r) {
    b <- 2*n - 2
    w <- 2*n*(m-1)
    a <- qt(0.975, b+w)^2 / (b+w)
    q <- (1-r)/(1+(m-1)*r)
    integral <- integrate(function(t) {
      phi <- (1 - 2i*t)^(-0.5) * (1 + 2i*t*a)^(-b/2) *
             (1 + 2i*t*a*q)^(-w/2)
      Im(phi) / t
    }, 0, Inf, rel.tol = 1e-10)
    0.5 + integral$value / pi
  }

  check_budget <- function(budget, expected) {
    # For any fixed m, more independent units increase power at every ICC.
    # Keeping the largest feasible n for each m therefore preserves all optima.
    m <- seq_len(budget %/% 4 - 10)
    n <- budget %/% (2 * (10 + m))
    stopifnot(all(n >= 2), all(2*n*(10+m) <= budget),
              all(2*(n+1)*(10+m) > budget))
    P <- vapply(rho, function(r) power_mean(n, m, r), numeric(length(m)))
    nominal <- P[, rho == 0.20]
    oracle <- apply(P, 2, max)
    loss <- -sweep(P, 2, oracle)
    grid_max <- apply(loss, 1, max)

    # Grid values lower-bound worst regret on the continuous ICC interval.
    # For x in [a,b], all power curves decrease weakly with ICC, hence
    # max_j P_j(x) - P_i(x) <= max_j P_j(a) - P_i(b). Regret itself need
    # not be monotone. This envelope bounds loss between adjacent grid points.
    stopifnot(max(apply(P, 1, diff)) < 1e-10)
    upper <- apply(-sweep(P[, -1], 2, head(oracle, -1)), 1, max)
    winner <- which.min(grid_max)
    # Even the upper bound for this choice beats every other grid lower bound.
    stopifnot(all(upper + 1e-10 >= grid_max),
              upper[winner] < min(grid_max[-winner]) - 1e-8)
    # The minimum power of each design is attained at the largest ICC.
    chosen <- c(nominal = which.max(nominal), minimax_regret = winner,
                maximin_power = which.max(P[, ncol(P)]))
    stopifnot(all(m[chosen] == expected))
    result <- data.frame(rule = names(chosen), m = m[chosen],
                         n_per_arm = n[chosen], spent = 2*n[chosen]*(10+m[chosen]),
                         P_at_020 = nominal[chosen], min_P = P[chosen,ncol(P)],
                         grid_loss = grid_max[chosen], ceiling = upper[chosen])
    cat(sprintf("\nBudget %d. %d integer reading counts and %d ICC values.\n",
                budget, length(m), length(rho)))
    print(result, row.names = FALSE, digits = 7)
    cat("Grid loss and ceiling bracket the maximum power loss over the interval.\n")
    cat(sprintf("Smallest competing grid loss at another m is %.8f.\n",
                min(grid_max[-winner])))
    # Cross-check the nominal powers of every feasible reading count by integration.
    err <- max(abs(nominal - mapply(quadrature, n, m, MoreArgs = list(r = 0.2))))
    cat(sprintf("Largest absolute disagreement with chi-square quadrature %.3g\n", err))
    stopifnot(err < 1e-8)
  }

  cat("All values are probabilities. Costs are in units of KRW 10,000.\n")
  check_budget(600, c(5, 5, 1))
  check_budget(1200, c(5, 3, 1))

  # A feasible one-reading design puts a finite upper bound on the search.
  n_one <- 2
  while (power_mean(n_one, 1, 0.2) < 0.8) n_one <- n_one + 1
  cap <- 22*n_one
  designs <- expand.grid(n = 2:n_one, m = seq_len(cap %/% 4 - 10))
  designs$cost <- with(designs, 2*n*(10+m))
  designs <- subset(designs, cost <= cap)
  designs$power <- with(designs, power_mean(n, m, 0.2))
  hit <- subset(designs, power >= 0.8)
  best <- subset(hit, cost == min(hit$cost))
  cat("\nLowest cost for at least 80% power at ICC 0.20\n")
  print(best, row.names = FALSE, digits = 8)
  stopifnot(nrow(best) == 1, best$n == 26, best$m == 7, best$cost == 884,
            max(subset(designs, cost < best$cost)$power) < 0.8,
            quadrature(best$n, best$m, 0.2) >= 0.8)

  m <- c(1, 2, 5, 10, 20, 40)
  n <- 600 %/% (2*(10+m))
  raw <- mapply(naive_size, n, m, MoreArgs = list(r = 0.2))
  unit <- mapply(quadrature, n, m, MoreArgs = list(r = 0.2, delta = 0))
  cat("\nNull rejection probabilities at budget 600 and ICC 0.20\n")
  print(data.frame(m, n_per_arm = n, all_readings = raw, unit_means = unit),
        row.names = FALSE, digits = 8)
  stopifnot(max(abs(unit - 0.05)) < 1e-8, abs(raw[1] - 0.05) < 1e-8,
            abs(raw[3] - 0.145051) < 1e-6, abs(raw[6] - 0.515474) < 1e-6,
            abs(naive_size(6, 40, 0) - 0.05) < 1e-8)
  cat("\nAll independent checks passed.\n")
})
