# Reproduce the central decision in Table 5. Only the standard R installation is needed.
# One row in 'plan' is a possible purchase. Costs below are in KRW.
# For an exploratory alternative, change the prices or the budgets and source again.
local({
  unit_cost <- 100000
  reading_cost <- 10000
  budgets <- c(6000000, 12000000)
  rho <- (100:900)/1000
  for (budget in budgets) {
    # Keep at least two independent units per group for the pooled t test.
    m <- seq_len(floor((budget/4 - unit_cost)/reading_cost))
    n <- floor(budget/(2 * (unit_cost + m*reading_cost)))
    plan <- data.frame(readings_per_unit=m, units_per_group=n,
                       total_KRW=2*n*(unit_cost + m*reading_cost))
    # One column per possible true correlation, one row per reading count.
    power <- vapply(rho, function(r) {
      unit_mean_sd <- sqrt(5 * (r + (1-r)/m))
      power.t.test(n=n, delta=1, sd=unit_mean_sd, sig.level=.05,
                   type="two.sample", alternative="two.sided", strict=TRUE)$power
    }, numeric(length(m)))
    dim(power) <- c(length(m), length(rho))
    # At each ICC compare each plan with the best affordable plan in that column.
    best <- apply(power, 2, max)
    loss_pp <- 100 * (matrix(best,nrow=length(m),ncol=length(rho),byrow=TRUE) - power)
    plan$power_at_020_pct <- 100 * power[,rho==.20]
    plan$lowest_power_pct <- 100 * apply(power,1,min)
    plan$maximum_loss_pp <- apply(loss_pp,1,max)
    # Compare the same integer designs by their worst relative precision.
    # This exploratory comparison uses precision = 1 / Var(group contrast).
    precision <- vapply(rho, function(r) n/(10*(r+(1-r)/m)), numeric(length(m)))
    rel_eff <- sweep(precision, 2, apply(precision,2,max), "/")
    plan$min_relative_efficiency_pct <- 100 * apply(rel_eff, 1, min)
    rounded <- round(sqrt((unit_cost/reading_cost)*(1-.20)/.20))
    rounded <- max(1,min(max(m),rounded))
    choices <- c(which.max(plan$power_at_020_pct), which.min(plan$maximum_loss_pp),
                 which.max(plan$lowest_power_pct), match(rounded,m),
                 which.max(power[,rho==.50]), which.max(plan$min_relative_efficiency_pct))
    selected <- plan[choices,]
    rownames(selected) <- c("Nominal","Minimax regret","Maximin power",
                            "Rounded continuous","Midpoint ICC","Maximin RE")
    cat(sprintf("\nBudget KRW %.0f  |  ICC 0.10 to 0.90 in steps of 0.001\n",budget))
    print(round(selected,2))
  }
})
