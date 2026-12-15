# Exploratory sensitivity check, added after the main pilot analysis.
# A historical study can estimate its own ICC well and still be a poor guide to
# a new study. The price of that mismatch is evaluated on the same 81-point grid.
# The design-choice weights are indexed by historical ICC. The power of each
# candidate is indexed by current ICC. All other inputs stay at their base values.
drift_grid <- combine(lapply(main_budgets, function(b) {
  d <- designs(b)
  g <- compare_plans(d,grid_rho)
  fixed <- policies[policies$budget==b & policies$rule=="Minimax regret", ]
  fixed_loss <- max(g$opt - g$p[match(fixed$m,d$m), ])
  combine(lapply(pilot_sizes, function(J0) {
    weights <- pselect[pselect$budget==b & pselect$J==J0, ]
    w <- stats::xtabs(probability ~ rho + m, data=weights)
    rr <- match(grid_rho,as.numeric(rownames(w)))
    cc <- match(as.numeric(colnames(w)),d$m)
    stopifnot(!anyNA(c(rr,cc)),max(abs(rowSums(w)-1)) < 1e-12)
    # Rows denote historical ICC, columns denote ICC in the new experiment.
    achieved <- as.matrix(w[rr,,drop=FALSE]) %*% g$p[cc,,drop=FALSE]
    loss <- -sweep(achieved,2,g$opt,"-")
    known <- pilot[pilot$budget==b & pilot$J==J0, ]
    stopifnot(min(loss) > -1e-10,
      max(abs(diag(loss)-known$expected_loss[match(grid_rho,known$rho)])) < 1e-10)
    distance <- abs(row(loss)-col(loss))
    ans <- combine(lapply(0:(length(grid_rho)-1),function(k0) {
      permitted <- which(distance<=k0)
      i <- permitted[which.max(loss[permitted])]
      r <- row(loss)[i]
      j <- col(loss)[i]
      data.frame(budget=b,J=J0,max_gap=k0/100,historical_icc=grid_rho[r],
        current_icc=grid_rho[j],expected_power=achieved[i],best_power=g$opt[j],
        worst_expected_loss=loss[i],fixed_m=fixed$m,fixed_worst_loss=fixed_loss,
        larger_than_fixed=loss[i] > fixed_loss+1e-12)
    }))
    stopifnot(all(diff(ans$worst_expected_loss)>= -1e-12),
              all(abs(ans$historical_icc-ans$current_icc) <= ans$max_gap+1e-12))
    ans
  }))
}))
save_csv(drift_grid,"pilot_mismatch")
