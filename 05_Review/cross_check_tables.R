# From 03_Analysis, run Rscript --vanilla ../05_Review/cross_check_tables.R
# Deterministic audit of the reference scenarios. Standard R only. No files are written.
# No model code is sourced. Squared t statistics are checked with noncentral F tails.
# Monetary inputs are in KRW 10,000. n counts independent units in a single arm.

local({
  get_table <- function(name, keys, rows = NULL) {
    path <- file.path("results", paste0(name, ".csv"))
    if (!file.exists(path)) stop("Missing table ", path, ". Run the analysis first.")
    x <- read.csv(path, stringsAsFactors = FALSE)
    if (!is.null(rows) && nrow(x) != rows) stop(name, " has an unexpected number of rows.")
    if (anyNA(x[keys]) || anyDuplicated(x[keys])) stop("Invalid keys in ", name)
    x
  }
  check <- function(x, y, label, tol = 1e-7) {
    stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)), all(is.finite(y)))
    error <- max(abs(x - y))
    if (error > tol) stop(label, " failed. Maximum absolute difference ", signif(error, 6))
    error
  }
  # A two-sided test squares to F(1, 2n-2) with noncentrality lambda^2.
  power_f <- function(B, m, rho, delta = 1, cu = 10, cr = 1) {
    n <- floor(B / (2 * (cu + cr*m)))
    stopifnot(all(n >= 2))
    df <- 2*n - 2
    ncp <- delta^2 * n * m / (10 * (1 + (m-1)*rho))
    1 - pf(qf(.95, 1, df), 1, df, ncp = ncp)
  }
  # Independent check of all Table 5 rules, including the added exploratory
  # relative-efficiency rule. A ratio of positive affine variance functions
  # is monotone or constant. Taking the minimum over competitors and ICCs
  # therefore only requires the two ICC endpoints for relative efficiency.
  policy <- get_table("policy_comparison",c("budget","rule"),12)
  bounds <- get_table("refined_loss_bounds",c("budget","lower_rho","upper_rho","m"))
  fine <- (100:900)/1000
  for (B in c(600,1200)) {
    m <- seq_len(B/4-10)
    n <- floor(B/(2*(10+m)))
    p <- matrix(power_f(B,rep(m,length(fine)),rep(fine,each=length(m))),nrow=length(m))
    loss <- apply(-sweep(p,2,apply(p,2,max),"-"),1,max)
    v_lo <- (1+9/m)/n
    v_hi <- (9+1/m)/n
    worst_re <- pmin(min(v_lo)/v_lo, min(v_hi)/v_hi)
    pick <- c("Nominal"=which.max(p[,101]),"Minimax regret"=which.min(loss),
              "Maximin power"=which.max(apply(p,1,min)),"Rounded continuous"=round(sqrt(40)),
              "Midpoint ICC"=which.max(p[,401]),"Maximin RE"=which.max(worst_re))
    z <- policy[policy$budget==B,]
    i <- unname(pick[z$rule])
    stopifnot(all(z$m==m[i]),all(z$n==n[i]),pick["Maximin RE"]==4)
    check(z$at_020,p[i,101],"Table 5 power")
    check(z$at_090,p[i,801],"Table 5 lowest power")
    check(z$worst_loss_grid,loss[i],"Table 5 power loss")
    check(z$min_relative_efficiency,worst_re[i],"Table 5 endpoint efficiency",1e-12)
    w <- subset(bounds,budget==B & upper_rho==.90)
    j <- match(z$m,w$m)
    stopifnot(!anyNA(j), all(w$upper[j]-w$lower[j] <= 1e-7),
              all(round(100*w$upper[j],2)==round(100*z$worst_loss_grid,2)),
              all(round(100*w$lower[j],2)==round(100*z$worst_loss_grid,2)))
    cat(sprintf("Table 5, budget %d. All six rules checked. Maximin RE m = %d, minimum RE %.8f.\n",
                B,pick["Maximin RE"],max(worst_re)))
  }

# Repeat the local budget comparison using noncentral F tails on all
  # affordable allocations. Verify both power objectives and the two
  # differences quoted in Section 4 at the larger budget.
  near <- get_table("budget_sensitivity", c("budget", "rule"), 8)
  stopifnot(setequal(near$budget, c(599,600,608,1200)))
  for (B in sort(unique(near$budget))) {
    m <- seq_len(floor(B/4 - 10))
    n <- floor(B/(2*(10+m)))
    p <- matrix(power_f(B, rep(m,length(fine)), rep(fine,each=length(m))), nrow=length(m))
    best <- apply(p,2,max)
    loss <- -sweep(p,2,best,"-")
    worst <- apply(loss,1,max)
    winner <- which.min(worst)
    ceiling <- max(head(best,-1) - p[winner,-1])
    stopifnot(ceiling < min(worst[-winner]))
    pick <- c("Nominal"=which.max(p[,fine==.20]),"Minimax regret"=winner)
    z <- near[near$budget==B,]
    i <- unname(pick[z$rule])
    stopifnot(all(z$m==m[i]), all(z$n==n[i]), all(z$cost==2*n[i]*(10+m[i])),
              all(z$left==B-z$cost), all(z$loss_upper>=z$loss_lower-1e-12),
              all(z$loss_upper-z$loss_lower<=1e-7),
              all(round(100*z$loss_upper,2)==round(100*z$loss_lower,2)))
    check(z$at_020,p[i,fine==.20],"Budget comparison power")
    check(z$loss_lower,worst[i],"Budget comparison loss")
    check(z$worst_rho,fine[apply(loss[i,,drop=FALSE],1,which.max)],"Budget comparison worst ICC")
    if (B==1200) {
      take <- unname(pick)
      stopifnot(round(-100*diff(p[take,fine==.20]),2)==3.45,
                round(-100*diff(worst[take]),2)==3.87)
    }
    cat(sprintf("Budget %d. Nominal m = %d, minimax-regret m = %d. Both allocations verified.\n",
                B,pick["Nominal"],winner))
  }

  grid <- (10:90) / 100
  # Enumerate every feasible m at maximum affordable n, without pruning ties in n.
  distribution <- function(B, cu = 10, cr = 1, delta = 1) {
    m <- seq_len(floor((B/4 - cu)/cr))
    matrix(power_f(B, rep(m, length(grid)), rep(grid, each = length(m)),
                   delta, cu, cr), nrow = length(m))
  }
  assess <- function(B, cu, cr, delta) {
    p <- distribution(B, cu, cr, delta)
    oracle <- apply(p, 2L, max)
    worst <- apply(t(oracle - t(p)), 1L, max)
    nominal <- p[, grid == .20]
    idx <- c(which.max(nominal), which.min(worst), which.max(apply(p, 1L, min)))
    c(idx, worst[idx], nominal[idx[1:2]])
  }
  s <- get_table("cost_effect_sensitivity", c("budget", "unit_cost", "reading_cost", "delta"), 144)
  stopifnot(all(s$budget %in% c(300,600,1200,3000)), all(s$unit_cost %in% c(5,10,20)),
            all(s$reading_cost %in% c(.5,1,2)), all(s$delta %in% c(.2,.5,.8,1)))
  ref <- t(mapply(assess, s$budget, s$unit_cost, s$reading_cost, s$delta))
  actual_choices <- as.matrix(s[c("nominal_m", "minimax_m", "maximin_m")])
  actual_metrics <- as.matrix(s[c("nominal_max_loss", "minimax_max_loss", "maximin_max_loss",
                                  "nominal_power", "minimax_at_nominal")])
  stopifnot(all(actual_choices == ref[,1:3]))
  design_error <- check(actual_metrics, ref[,4:8], "Sensitivity scenarios")
  cat(sprintf("144 scenarios. All three decisions match. Maximum error %.3g.\n", design_error))

  # Derive the historical selection probabilities from a beta variable.
  # For k=3, the ratio of raw between- and within-unit sums of squares equals
  # (1+2*rho)/(1-rho) times X/Y, where X,Y are independent chi-square variables.
  # X/(X+Y) follows Beta((J-1)/2,J). The ICC transformation is increasing.
  # The first and last bins include the full lower and upper tails after clipping.
  h <- get_table("historical_pilots", c("budget", "J", "rho"), 486)
  weights <- get_table("pilot_choice_probabilities", c("budget", "J", "rho", "m"))
  stopifnot(all(h$budget %in% c(600,1200)), all(h$rho %in% grid),
            all(h$J %in% c(10,30,100)), all(h$k == 3), all(weights$probability >= -1e-14))
  powers <- list("600" = distribution(600), "1200" = distribution(1200))
  choices <- lapply(powers, function(p) apply(p, 2L, which.max))
  max_pilot <- 0
  used <- 0L
  for (i in seq_len(nrow(h))) {
    b <- h$budget[i]
    j <- h$J[i]
    r <- h$rho[i]
    probability_below <- function(x) {
      ratio <- (j-1)/(2*j) * (1+2*x)/(1-x) * (1-r)/(1+2*r)
      pbeta(ratio/(1+ratio), (j-1)/2, j)
    }
    masses <- diff(c(0, probability_below((10:89 + .5)/100), 1))
    chosen <- choices[[as.character(b)]]
    freq <- weights[weights$budget == b & weights$J == j & weights$rho == r,]
    used <- used + nrow(freq)
    stopifnot(setequal(freq$m, chosen), abs(sum(freq$probability)-1) < 1e-10)
    # Combine labels explicitly, independent of their order in the output.
    expected <- vapply(freq$m, function(m) sum(masses[chosen == m]), numeric(1))
    oracle_m <- chosen[grid == r]
    stopifnot(h$oracle_m[i] == oracle_m)
    oracle_power <- power_f(b, oracle_m, r)
    achieved <- sum(expected * power_f(b, freq$m, r))
    max_pilot <- max(max_pilot,
      check(freq$probability, expected, "Choice probabilities", 1e-10),
      check(h$probability_optimal[i], expected[freq$m == oracle_m], "Optimal choice", 1e-10),
      check(h$probability_negative[i], probability_below(0), "Negative ICC", 1e-10),
      check(h$probability_clipped[i], probability_below(.1)+1-probability_below(.9),
            "Clipped ICC", 1e-10),
      check(h$expected_power[i], achieved, "Expected pilot power"),
      check(h$expected_loss[i], oracle_power-achieved, "Expected pilot loss"))
  }
  stopifnot(used == nrow(weights))
  cat(sprintf("486 pilot settings. All %d choice weights checked. Maximum error %.3g.\n",
              used, max_pilot))

  # Verify the exploratory drift analysis. Enumerate all pairs of historical
  # and current ICCs, assigning the rechecked choice weights to historical values.
  drift <- get_table("pilot_mismatch", c("budget","J","max_gap"),486)
  err_drift <- 0
  for (b in c(600,1200)) for (j in c(10,30,100)) {
    x <- drift[drift$budget==b & drift$J==j,]
    stopifnot(setequal(x$max_gap,(0:80)/100))
    pm <- powers[[as.character(b)]]
    opt <- apply(pm,2,max)
    fixed <- which.min(apply(t(opt-t(pm)),1,max))
    fixed_loss <- max(opt-pm[fixed,])
    expected <- vapply(grid, function(r) {
      z <- weights[weights$budget==b & weights$J==j & weights$rho==r,]
      colSums(pm[z$m, ,drop=FALSE]*z$probability)
    },numeric(length(grid)))
    loss <- opt-expected
    gap <- abs(outer(10:90,10:90,"-"))
    worst <- vapply(x$max_gap,function(a) max(loss[gap<=round(100*a)]),numeric(1))
    ij <- cbind(match(x$current_icc,grid),match(x$historical_icc,grid))
    stopifnot(all(x$fixed_m==fixed),all(x$larger_than_fixed==(worst>fixed_loss+1e-12)),
              all(gap[ij]<=round(100*x$max_gap)))
    err_drift <- max(err_drift, check(x$worst_expected_loss,worst,"Mismatch loss"),
                     check(loss[ij],worst,"Worst ICC pair"),
                     check(x$expected_power,expected[ij],"Power under mismatch"),
                     check(x$best_power,opt[ij[,1]],"Benchmark under mismatch"),
                     check(x$fixed_worst_loss,rep(fixed_loss,nrow(x)),"Fixed loss"))
  }
  cat(sprintf("486 historical ICC gap bounds. Maximum error %.3g.\n",err_drift))

  # For each Gaussian experiment, let d = 2n-2, h = 2n(m-1). Let X and Y be
  # independent chi-squares on d and h degrees of freedom in the unit-mean
  # and within-unit residual subspaces. R = X/(X+Y) is independent of X+Y.
  # After conditioning on R, the squared contrast divided by the true variance
  # and by (X+Y)/(d+h) is a noncentral F(1,d+h). The estimated variance
  # factors relative to this denominator are
  #     naive       q + (1-q)R, with q = within variance / (m * unit-mean variance)
  #     unit means  R(d+h)/d
  #     REML        maximum of those two factors, including boundary fits.
  # REML and unit means use critical values for d, not d+h, by study definition.
  # Integrate over the beta fraction, splitting the REML integrand at its kink.
  probability <- function(n, m, rho, method, delta) {
    d <- 2*n-2
    h <- 2*n*(m-1)
    q <- (1-rho)/(1+(m-1)*rho)
    nc <- delta^2*n*m/(10*(1+(m-1)*rho))
    if (m == 1 || method == "unit") return(1 - pf(qf(.95,1,d),1,d,ncp=nc))
    critical <- qf(.95,1,if (method == "naive") d+h else d)
    tail_probability <- function(u) {
      R <- qbeta(u, d/2, h/2)
      factor <- q + (1-q)*R
      if (method == "reml") factor <- pmax(factor, R*(d+h)/d)
      1 - pf(critical*factor, 1, d+h, ncp=nc)
    }
    split <- pbeta(q*d/(h+q*d), d/2, h/2)
    quad <- function(lo, hi) integrate(tail_probability, lo, hi, rel.tol=1e-8,
                                       subdivisions=500L)$value
    if (method == "naive" || split < 1e-10) return(quad(0,1))
    quad(0,split) + quad(split,1)
  }
  z <- get_table("normal_experiments", c("rho", "m", "method"), 342)
  stopifnot(all(z$rho %in% ((1:9)/10)), all(z$m %in% c(1:8,10,15,20,30,40)),
            all(z$n == floor(300/(10+z$m))), all(z$experiments == 50000),
            all(z$method %in% c("unit", "naive", "reml")),
            all(z$method != "reml" | z$m > 1))
  p0 <- with(z, mapply(probability,n,m,rho,method,0))
  p1 <- with(z, mapply(probability,n,m,rho,method,1))
  unit <- z$method == "unit"
  reml <- z$method == "reml"
  exact_error <- max(check(z$theoretical_size[!reml], p0[!reml], "Gaussian size"),
                     check(z$exact_power[unit], p1[unit], "Gaussian power"))
  # The REML fit reaches the boundary exactly when the two variance factors cross.
  boundary <- with(z[reml,], {
    q <- (1-rho)/(1+(m-1)*rho)
    d <- 2*n-2
    h <- 2*n*(m-1)
    pbeta(q*d/(h+q*d), d/2, h/2)
  })
  check(z$boundary_theory[reml], boundary, "REML boundary", 1e-10)
  stopifnot(all(abs(z$boundary[reml]-boundary) <=
                  5*sqrt(boundary*(1-boundary)/z$experiments[reml])+1/z$experiments[reml]))
  # Mirror the protocol's five standard errors plus one event tolerance.
  deviation <- function(observed, expected) {
    se <- sqrt(expected*(1-expected)/z$experiments)
    stopifnot(all(is.finite(se)), all(se > 0),
              all(abs(observed-expected) <= 5*se+1/z$experiments))
    max(abs(observed-expected)/se)
  }
  max_z <- max(deviation(z$size, p0), deviation(z$rejection_at_delta1, p1))
  cat(sprintf("342 Gaussian rows, including %d REML rows. Maximum formula error %.3g.\n",
              sum(reml), exact_error))
  cat(sprintf("All 684 rejection rates passed. Largest discrepancy %.3f Monte Carlo SEs.\n",
              max_z))
  cat("Independent table checks passed.\n")
})
