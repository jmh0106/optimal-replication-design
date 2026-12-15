# Compare ordinary raw-data fits with analytic standard errors and a fitted LMM.
raw_draw <- function(n,m,rho,delta=effect) {
  u <- rnorm(2*n,0,sqrt(S*rho))
  id <- rep(seq_along(u), each=m)
  group <- as.integer(id>n)
  data.frame(unit=factor(id), group=group, reading=rep(seq_len(m),2*n),
             value=delta*group + u[id] + rnorm(2*n*m,0,sqrt(S*(1-rho))))
}
raw_stats <- function(dat) {
  n <- nlevels(dat$unit)/2
  m <- nrow(dat)/(2*n)
  mu <- as.numeric(tapply(dat$value,dat$unit,mean))
  grp <- as.numeric(tapply(dat$group,dat$unit,mean))
  A <- sum((mu-ave(mu,grp))^2)
  W <- sum((dat$value - mu[as.integer(dat$unit)])^2)
  D <- mean(mu[grp==1])-mean(mu[grp==0])
  e <- std_errors(A,W,n,m)
  mean_test <- t.test(mu[grp==1],mu[grp==0],var.equal=TRUE)
  naive_test <- t.test(dat$value[dat$group==1],dat$value[dat$group==0],var.equal=TRUE)
  stopifnot(abs(D/e$unit - mean_test$statistic) < 1e-9,
            abs(D/e$naive - naive_test$statistic) < 1e-9)
  list(D=D, e=e, units=data.frame(unit=levels(dat$unit),group=grp,mean=mu),
       mean_test=mean_test, naive_test=naive_test)
}
set.seed(seeds["illustration"])
example <- raw_draw(20,5,.2)
ex <- raw_stats(example)
save_csv(example,"example_readings")
save_csv(ex$units,"example_means")
example_table <- data.frame(method=c("Naive","Unit means"),contrast=ex$D,
                            SE=c(ex$e$naive,ex$e$unit),
                            df=c(unname(ex$naive_test$parameter),unname(ex$mean_test$parameter)),
                            t=c(unname(ex$naive_test$statistic),unname(ex$mean_test$statistic)),
                            lo=c(ex$naive_test$conf.int[1],ex$mean_test$conf.int[1]),
                            hi=c(ex$naive_test$conf.int[2],ex$mean_test$conf.int[2]),
                            p=c(ex$naive_test$p.value,ex$mean_test$p.value))
save_csv(example_table,"example_tests")
stopifnot(nrow(example)==200, nrow(ex$units)==40)

# Automated checks use a tolerance of five Monte Carlo SEs plus one event.
check_rate <- function(label, actual, expected, mcse, trials=M) {
  use <- is.finite(expected)
  stopifnot(any(use),all(is.finite(actual[use])),all(is.finite(mcse[use])))
  discrepancy <- abs(actual[use]-expected[use])
  relative <- discrepancy / (5*mcse[use]+1/trials)
  if (any(relative>1)) stop("Inspect sampling discrepancy for ",label)
  data.frame(check=label, comparisons=sum(use), max_abs_error=max(discrepancy),
             largest_fraction_of_tolerance=max(relative))
}
rate_checks <- rbind(
  check_rate("Null rejection",sim$size,sim$theoretical_size,rate_se(sim$theoretical_size,M)),
  check_rate("Unit-mean power",sim$rejection_at_delta1,sim$exact_power,rate_se(sim$exact_power,M)),
  check_rate("Boundary frequency",sim$boundary,sim$boundary_theory,rate_se(sim$boundary_theory,M)),
  check_rate("Expected pilot power",pilot$simulated_power,pilot$expected_power,pilot$mcse),
  check_rate("Negative pilot ICC",pilot$raw_fraction_negative,pilot$probability_negative,
             rate_se(pilot$probability_negative,M)))
save_csv(rate_checks,"sampling_checks")
stopifnot(nrow(sim)==(13*3-1)*9, nrow(pilot)==2*3*81, all(abs(aggregate(probability~budget+rho+J,pselect,sum)$probability-1)<1e-9),
          all(pilot$expected_loss > -1e-10), all(policies$cost<=policies$budget))
for (b in main_budgets) {
  ref <- all_designs[all_designs$budget==b,]
  exact_R <- power.t.test(n=ref$n,delta=effect,sd=sqrt(v_mean(ref$m,rho0)),
                          sig.level=alpha,type="two.sample",alternative="two.sided",strict=TRUE)$power
  stopifnot(max(abs(exact_R-ref$at_020))<1e-9)
}
# Null example patterned on Eisner (2021), Figure 1. Both SDs equal, hence ICC = .5.
prior_check <- data.frame(n=3,m=5,rho=.5,naive_null=naive_size(3,5,.5))
save_csv(prior_check,"published_example_check")
print(rate_checks, digits=4, row.names=FALSE)
if (!core_only) {
  set.seed(seeds["raw_audit"])
  checks <- expand.grid(draw=1:12, m=c(2,5,10,40), rho=c(.10,.20,.90))
  fits <- combine(lapply(seq_len(nrow(checks)),function(i) {
    z <- checks[i,]
    dat <- raw_draw(d0$n[z$m],z$m,z$rho)
    st <- raw_stats(dat)
    ctrl <- lme4::lmerControl(optimizer="bobyqa",optCtrl=list(rhoend=1e-9),
                              check.conv.singular="ignore")
    fit <- lme4::lmer(value ~ group + (1 | unit),data=dat,REML=TRUE,control=ctrl)
    msg <- fit@optinfo$conv$lme4$messages
    conv <- is.null(msg) && isTRUE(fit@optinfo$conv$opt == 0)
    cbind(z, data.frame(contrast_raw=st$D, contrast_fit=unname(lme4::fixef(fit)[2]),
          se_formula=st$e$reml, se_fit=sqrt(as.matrix(vcov(fit))[2,2]),
          unit_var_formula=st$e$variance_unit, unit_var_fit=as.numeric(lme4::VarCorr(fit)$unit),
          error_var_formula=st$e$variance_error, error_var_fit=sigma(fit)^2,
          boundary=st$e$boundary, singular=lme4::isSingular(fit),converged=conv))
  }))
  save_csv(fits,"lmer_audit")
  fit_checks <- data.frame(fits=nrow(fits),converged=sum(fits$converged),
    boundary=sum(fits$boundary),disagree=sum(fits$boundary!=fits$singular),
    max_contrast=max(abs(fits$contrast_raw-fits$contrast_fit)),
    max_SE=max(abs(fits$se_fit-fits$se_formula)),
    max_unit_variance=max(abs(fits$unit_var_fit-fits$unit_var_formula)),
    max_error_variance=max(abs(fits$error_var_fit-fits$error_var_formula)))
  print(fit_checks,digits=4,row.names=FALSE)
  stopifnot(all(fits$converged), any(fits$boundary), any(!fits$boundary),
            fit_checks$max_contrast<1e-7, fit_checks$max_SE<1e-5,
            fit_checks$max_unit_variance<1e-4, fit_checks$max_error_variance<1e-4)
  save_csv(fit_checks,"fit_checks")
}
