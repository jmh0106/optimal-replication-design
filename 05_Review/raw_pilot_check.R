# Standalone check. From 03_Analysis run Rscript --vanilla ../05_Review/raw_pilot_check.R
# Base R only. This script reads no project files and writes no files.
local({
  seed <- 320708L
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  J <- 10L
  k <- 3L
  rho <- 0.20
  S <- 5
  B <- 600L                  # KRW 10,000 per budget unit
  runs <- 100000L
  batch <- 1000L
  grid <- (10:90) / 100

  # The new study has two balanced arms. For each possible planning ICC
  # choose the affordable integer design with the highest two-sided power.
  m <- seq_len(floor(B / 4 - 10))
  n <- floor(B / (2 * (10 + m)))
  power_at <- function(r) {
    power.t.test(n = n, delta = 1, sd = sqrt(S * (r + (1-r) / m)),
                 sig.level = 0.05, type = "two.sample",
                 alternative = "two.sided", strict = TRUE)$power
  }
  choice <- vapply(grid, function(r) {
    p <- power_at(r)
    m[which(p >= max(p) - 1e-12)[1L]]
  }, integer(1))
  current_power <- power_at(rho)
  stopifnot(choice[grid == rho] == 5L)

  # The scaled MSB/MSW ratio is F distributed under the historical model.
  # Endpoint bins absorb every estimate clipped to the planning interval.
  cdf_icc <- function(x) {
    threshold <- (1 + (k-1)*x) / (1-x)
    scale <- (1 + (k-1)*rho) / (1-rho)
    pf(threshold / scale, df1 = J-1, df2 = J*(k-1))
  }
  cutoffs <- (head(grid, -1) + tail(grid, -1)) / 2
  weights <- diff(c(0, cdf_icc(cutoffs), 1))
  stopifnot(all(weights >= 0), abs(sum(weights) - 1) < 1e-12)
  exact <- c(cdf_icc(0), sum(weights[choice == 5L]),
             sum(weights * current_power[choice]))

  # Each raw-data row is one historical unit with k repeated measurements.
  # Each consecutive block of J rows forms a separate pilot. Compute both
  # mean squares directly from the observations before clipping or rounding.
  negative <- 0L
  counts <- integer(length(m))
  for (start in seq.int(1L, runs, by = batch)) {
    size <- min(batch, runs - start + 1L)
    intercepts <- rnorm(J * size, sd = sqrt(S * rho))
    errors <- matrix(rnorm(J * size * k, sd = sqrt(S * (1-rho))), ncol = k)
    readings <- errors + intercepts
    means <- rowMeans(readings)
    by_pilot <- matrix(means, nrow = J)
    centered <- by_pilot - rep(colMeans(by_pilot), each = J)
    msb <- k * colSums(centered^2) / (J-1)
    residual_ss <- rowSums((readings - means)^2)
    msw <- colSums(matrix(residual_ss, nrow = J)) / (J * (k-1))
    raw <- (msb - msw) / (msb + (k-1)*msw)
    negative <- negative + sum(raw < 0)
    bin <- as.integer(round(100 * pmin(0.90, pmax(0.10, raw)))) - 9L
    counts <- counts + tabulate(choice[bin], nbins = length(m))
  }
  stopifnot(sum(counts) == runs)

  # Average the conditional power for the chosen design. The only random
  # quantity in this estimate is the historical pilot, not a new test result.
  simulated <- c(negative / runs, counts[5L] / runs,
                 sum(counts * current_power) / runs)
  rates <- simulated[1:2]
  power_var <- sum(counts * (current_power - simulated[3L])^2) / (runs-1)
  mcse <- sqrt(c(rates * (1-rates), power_var) / runs)
  pass <- abs(simulated - exact) <= 5 * mcse + 1/runs
  cat(sprintf("%d complete historical pilots, seed %d. Values are probabilities.\n", runs, seed))
  cat(sprintf("%-25s %11s %11s %11s %6s\n", "Quantity", "Exact", "Simulated", "MC SE", "Check"))
  labels <- c("Negative raw ICC", "Choose five readings", "Expected current power")
  cat(sprintf("%-25s %11.8f %11.8f %11.8f %6s\n",
              labels, exact, simulated, mcse, ifelse(pass, "PASS", "FAIL")), sep = "")
  if (!all(pass)) stop("A discrepancy exceeded five Monte Carlo SEs plus one count.")
})
