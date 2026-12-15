# What does the budget buy? No simulated estimates enter the allocation decision.
main_budgets <- c(B0, 2*B0)
design_tables <- decision_tables <- oracle_tables <- cert_tables <- list()
for (b in main_budgets) {
  d <- designs(b)
  a <- compare_plans(d, fine_rho)
  stopifnot(a$choices$certified)
  tt <- data.frame(budget = b, d,
                   at_010 = a$p[,1], at_020 = a$p[,101], at_050 = a$p[,401],
                   at_090 = a$p[,801], worst_loss_grid = a$lower,
                   worst_loss_upper = a$upper,
                   worst_rho_grid = fine_rho[apply(a$regret, 1, which.max)])
  key <- as.character(b)
  design_tables[[key]] <- tt
  # Exploratory comparison with the relative-efficiency criterion of
  # van Breukelen and Candel (2015). Here the benchmark is an affordable
  # balanced integer design under the same prices as the power analysis.
  # At each ICC, relative efficiency = minimum contrast variance / own variance.
  contrast_var <- vapply(fine_rho, function(r) 2*v_mean(d$m,r)/d$n, numeric(nrow(d)))
  relative_eff <- sweep(1/contrast_var, 2, apply(contrast_var,2,min), "*")
  min_re <- apply(relative_eff, 1, min)
  stopifnot(all(min_re > 0), all(relative_eff <= 1 + 1e-12))
  kept <- c(a$choices$nominal_m, a$choices$minimax_m, a$choices$maximin_m,
            round(continuous_m(rho0)), nominal_m(d, .50), d$m[first_high(min_re)])
  decision_tables[[key]] <- data.frame(
    rule = c("Nominal", "Minimax regret", "Maximin power", "Rounded continuous", "Midpoint ICC",
             "Maximin RE"),
    tt[match(kept, d$m), ], min_relative_efficiency = min_re[match(kept,d$m)],
    row.names = NULL)
  oracle_tables[[key]] <- data.frame(budget = b, rho = fine_rho, oracle_m = d$m[a$idx],
    oracle_n = d$n[a$idx], best_power = a$opt, continuous_m = continuous_m(fine_rho),
    nominal_power = a$p[kept[1],], minimax_power = a$p[kept[2],], maximin_power = a$p[kept[3],])
  cert_tables[[key]] <- cbind(budget = b, a$choices)
}
combine <- function(x) do.call(rbind, unname(x))
all_designs <- combine(design_tables)
policies <- combine(decision_tables)
oracle <- combine(oracle_tables)
save_csv(all_designs, "all_integer_designs")
save_csv(policies, "policy_comparison")
save_csv(oracle, "oracle_curves")
save_csv(combine(cert_tables), "continuous_bounds")
print(policies[,c("budget","rule","m","n","at_020","worst_loss_grid","min_relative_efficiency")], digits = 5, row.names = FALSE)

# Exact search for the least cost to attain 80% power at the nominal ICC.
# A known feasible m=1 bounds the search. Increase n until the target is reached.
least_n <- function(m, rho = rho0, delta = effect, target = .80) {
  lo <- 1
  hi <- 2
  while (exact_power(hi, m, rho, delta) < target) hi <- 2*hi
  while (hi - lo > 1) {
    mid <- floor((hi + lo)/2)
    if (exact_power(mid, m, rho, delta) >= target) hi <- mid else lo <- mid
  }
  hi
}
cap <- 2 * least_n(1)*(cost_unit+cost_read)
# Even infinitely many repeats need the following minimum n per arm.
n_floor <- least_n(Inf)
mcand <- seq_len(floor((cap/(2*n_floor) - cost_unit)/cost_read))
nneed <- vapply(mcand, least_n, FUN.VALUE = 0)
target_table <- data.frame(m = mcand, n = nneed, total_units = 2*nneed,
                           cost = 2*nneed*(cost_unit + mcand*cost_read),
                           power = exact_power(nneed, mcand, rho0),
                           power_one_pair_less = exact_power(nneed-1, mcand, rho0))
stopifnot(all(target_table$power >= .80), all(target_table$power_one_pair_less < .80),
          2*n_floor*(cost_unit+(max(mcand)+1)*cost_read) > cap)
save_csv(target_table, "budget_for_80pct")
print(target_table[which.min(target_table$cost),], row.names = FALSE, digits = 6)

# An explicit map from a possibly incorrect planning ICC to actual power.
d0 <- designs()
g <- compare_plans(d0, grid_rho)
ix <- expand.grid(assumed = seq_along(grid_rho), actual = seq_along(grid_rho))
err <- data.frame(assumed = grid_rho[ix$assumed], actual = grid_rho[ix$actual],
                  chosen_m = d0$m[g$idx[ix$assumed]], oracle_m = d0$m[g$idx[ix$actual]],
                  power = g$p[cbind(g$idx[ix$assumed], ix$actual)], optimal_power = g$opt[ix$actual])
err$loss <- err$optimal_power - err$power
save_csv(err, "icc_misspecification")
stopifnot(max(abs(err$loss[err$assumed == err$actual])) < 1e-10)
intervals <- combine(lapply(main_budgets, function(b) combine(lapply(c(.30,.90), function(u) {
  a <- compare_plans(designs(b), fine_rho[fine_rho <= u])
  cbind(budget = b, lower_rho = .10, upper_rho = u, a$choices)
}))))
save_csv(intervals, "icc_intervals")

# Sensitivity scenarios in this file use a .01 grid, not a claim about every real ICC.
# A higher m at identical n strictly improves power for positive effects and ICC < 1.
scenarios <- expand.grid(budget = c(300,600,1200,3000), unit_cost = c(5,10,20),
                         reading_cost = c(.5,1,2), delta = c(.2,.5,.8,1))
sweep_table <- combine(lapply(seq_len(nrow(scenarios)), function(i) {
  sc <- scenarios[i,]
  d <- designs(sc$budget, sc$unit_cost, sc$reading_cost)
  keep <- !duplicated(d$n, fromLast=TRUE)
  z <- compare_plans(d[keep,], grid_rho, sc$delta)$choices
  # Bounds for the pruned grid are not used as a certificate.
  cbind(sc, feasible = nrow(d), candidates = sum(keep), z[,1:8])
}))
stopifnot(nrow(sweep_table) == 144, all(sweep_table$minimax_max_loss <= sweep_table$nominal_max_loss + 1e-10))
save_csv(sweep_table, "cost_effect_sensitivity")

# Tighten the interval certificate for the selected designs only. Split any
# interval whose upper bound is not yet within tolerance of the known worst loss.
tighten <- function(budget, chosen_m, lo, hi, tol=1e-7) {
  d <- designs(budget)
  query <- function(rho) {
    pow <- power_matrix(d,rho)
    data.frame(icc=rho, best=apply(pow,2,max), chosen=pow[chosen_m,])
  }
  x <- query(seq(lo,hi,by=.001))
  for (step in 0:35) {
    loss <- x$best-x$chosen
    lower <- max(loss)
    bound <- head(x$best,-1)-tail(x$chosen,-1)
    upper <- max(bound)
    if (upper <= lower+tol) break
    active <- which(bound > lower+tol)
    mid <- (x$icc[active]+x$icc[active+1])/2
    x <- rbind(x, query(mid))
    x <- x[order(x$icc),]
  }
  stopifnot(upper >= lower-1e-10, upper-lower <= tol)
  data.frame(budget, lower_rho=lo, upper_rho=hi, m=chosen_m,
             observed_worst_icc=x$icc[which.max(loss)], lower, upper,
             refinements=step, evaluations=nrow(x))
}
refined <- combine(lapply(seq_len(nrow(intervals)), function(i) {
  z <- intervals[i,]
  selected <- c(z$nominal_m,z$minimax_m,z$maximin_m)
  # Cover all additional Table 5 designs on the full ICC interval.
  if (z$upper_rho == .90) selected <- c(selected,policies$m[policies$budget==z$budget])
  combine(lapply(unique(selected),function(m)
    tighten(z$budget, m, z$lower_rho, z$upper_rho)))
}))
save_csv(refined,"refined_loss_bounds")

# Exploratory analysis around the original budget (Sections 3.7 and 4.1).
# Lower the cap by one reading fee, then check the cost of adding one unit
# per arm to the six-reading design. The main two budgets serve as anchors.
budget_sensitivity <- local({
  rounded_m <- round(continuous_m(rho0))
  price <- cost_unit + rounded_m*cost_read
  next_pair <- 2 * (floor(B0 / (2*price)) + 1) * price
  caps <- sort(unique(c(B0 - cost_read, B0, next_pair, 2*B0)))
  combine(lapply(caps, function(cap) {
    plans <- designs(cap)
    decision <- compare_plans(plans, fine_rho)
    z <- decision$choices
    stopifnot(z$certified)
    m <- c(z$nominal_m, z$minimax_m)
    j <- match(m, plans$m)
    # Tighten both bounds before rounding the worst losses to percentage points.
    limits <- combine(lapply(unique(m), function(k) tighten(cap, k, min(fine_rho), max(fine_rho))))
    lim <- limits[match(m, limits$m), ]
    stopifnot(all(round(100*lim$lower, 2) == round(100*lim$upper, 2)))
    data.frame(budget=cap, rule=c("Nominal", "Minimax regret"), m=m,
               n=plans$n[j], cost=plans$cost[j], left=plans$left[j],
               at_020=decision$p[j, match(rho0, fine_rho)],
               worst_rho=lim$observed_worst_icc, loss_lower=lim$lower,
               loss_upper=lim$upper, row.names=NULL)
  }))
})
save_csv(budget_sensitivity, "budget_sensitivity")
