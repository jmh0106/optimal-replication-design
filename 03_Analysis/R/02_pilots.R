# A separate historical pilot costs nothing in the main budget.
# At k=3 readings for each of J independent units, use the one-way ICC(1,1).
# First compute exact selection probabilities, then simulate for a check.
k <- 3L
pilot_sizes <- c(10L,30L,100L)
pilot_cutoffs <- (grid_rho[-1]+grid_rho[-length(grid_rho)])/2
cdf_icc <- function(x, rho, J) {
  pf(((1+(k-1)*x)/(1-x)) * ((1-rho)/(1+(k-1)*rho)), J-1, J*(k-1))
}
pilot_bins <- function(rho, J) {
  v <- diff(c(0, cdf_icc(pilot_cutoffs, rho, J), 1))
  stopifnot(min(v) >= -1e-14, abs(sum(v)-1)<1e-12)
  v
}
pilot_records <- pilot_probabilities <- list()
set.seed(seeds["historical"])
for (b in main_budgets) {
  d <- designs(b)
  a <- compare_plans(d, grid_rho)
  fixed_m <- policies$m[policies$budget == b & policies$rule == "Minimax regret"]
  for (J in pilot_sizes) {
    for (j in seq_along(grid_rho)) {
      rho <- grid_rho[j]
      key <- paste(b,J,j,sep="_")
      prob <- pilot_bins(rho, J)
      powers <- a$p[a$idx,j]
      expected <- sum(powers*prob)
      # Rows with nearby assumed ICCs can lead to the same integer design.
      pilot_probabilities[[key]] <- data.frame(budget=b, J=J, rho=rho,
        m=sort(unique(d$m[a$idx])),
        probability=as.numeric(rowsum(matrix(prob, ncol=1), d$m[a$idx], reorder=TRUE)))
      # Verify the planning rule with independent simulated sums of squares.
      d1 <- J-1
      d2 <- J*(k-1)
      between <- S*(1+(k-1)*rho)*rchisq(M,d1)/d1
      within <- S*(1-rho)*rchisq(M,d2)/d2
      raw <- (between-within)/(between+(k-1)*within)
      bin <- findInterval(raw, pilot_cutoffs)+1L
      draw <- powers[bin]
      pilot_records[[key]] <- data.frame(
        budget=b, J=J, k=k, rho=rho, oracle_m=d$m[a$idx[j]], oracle_power=a$opt[j],
        fixed_m=fixed_m, fixed_power=a$p[fixed_m,j],
        expected_power=expected, expected_loss=a$opt[j]-expected,
        probability_optimal=sum(prob[d$m[a$idx] == d$m[a$idx[j]]]),
        probability_negative=cdf_icc(0,rho,J), probability_clipped=cdf_icc(.10,rho,J)+1-cdf_icc(.90,rho,J),
        raw_q05=unname(quantile(raw,.05)), raw_median=median(raw), raw_q95=unname(quantile(raw,.95)),
        raw_fraction_negative=mean(raw<0), simulated_power=mean(draw), mcse=sd(draw)/sqrt(M),
        simulations=M)
    }
  }
}
pilot <- combine(pilot_records)
pselect <- combine(pilot_probabilities)
save_csv(pilot, "historical_pilots")
save_csv(pselect, "pilot_choice_probabilities")
pilot_worst <- combine(lapply(split(pilot, list(pilot$budget, pilot$J)), function(z) {
  d <- z[which.max(z$expected_loss),]
  data.frame(budget=d$budget, J=d$J, worst_expected_loss=d$expected_loss, at_rho=d$rho,
             nominal_expected_power=z$expected_power[z$rho==rho0],
             nominal_negative=z$probability_negative[z$rho==rho0],
             nominal_chance_best=z$probability_optimal[z$rho==rho0])
}))
save_csv(pilot_worst, "historical_summary")
print(pilot_worst, digits=5, row.names=FALSE)
