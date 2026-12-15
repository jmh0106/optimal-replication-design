# Independent Gaussian projections provide an exact finite-sample shortcut.
# A is the within-arm sum of squared unit-mean residuals. W is the within-unit SS.
# The alternative shifts the same null contrast by delta to pair the experiments.
measurements <- c(1:8,10,15,20,30,40)
simulation_rhos <- (1:9)/10
rate_se <- function(x, N) sqrt(x*(1-x)/N)

naive_size <- function(n, m, rho) {
  if (m == 1 || rho == 0) return(alpha)
  df_a <- 2*n - 2
  df_w <- 2*n*(m-1)
  df <- df_a + df_w
  q <- (1-rho)/(1+(m-1)*rho)
  threshold <- qt(1-alpha/2, df)
  stats::integrate(function(u) {
    fraction <- qbeta(u, df_a/2, df_w/2)
    2*pt(-threshold*sqrt(q + (1-q)*fraction), df)
  }, lower=0, upper=1, rel.tol=1e-9, subdivisions=1000L)$value
}

std_errors <- function(A, W, n, m) {
  d <- 2*n - 2
  h <- 2*n*(m-1)
  va <- A/d
  pooled <- (m*A+W)/(d+h)
  out <- list(unit=sqrt(2*va/n), naive=sqrt(2*pooled/(n*m)))
  if (m > 1) {
    hit <- m*va <= W/h
    # The REML estimate pools both orthogonal mean squares at the boundary.
    out$reml <- sqrt(2*ifelse(hit,pooled/m,va)/n)
    out$variance_unit <- pmax(0, va - W/(h*m))
    out$variance_error <- ifelse(hit, pooled, W/h)
    out$boundary <- hit
  }
  out
}
one_cell <- function(n, m, rho, N = M) {
  d <- 2*n-2
  h <- 2*n*(m-1)
  v <- v_mean(m,rho)
  D <- rnorm(N, 0, sqrt(2*v/n))
  A <- v*rchisq(N,d)
  W <- if (m>1) S*(1-rho)*rchisq(N,h) else 0
  e <- std_errors(A,W,n,m)
  mth <- c("naive","unit", if (m>1) "reml")
  cutoff <- qt(1-alpha/2,d)
  null_ref <- abs(D) > cutoff*e$unit
  alt_ref <- abs(D+effect) > cutoff*e$unit
  combine(lapply(mth, function(which_test) {
    crit <- if (which_test == "naive") qt(1-alpha/2,d+h) else cutoff
    reject0 <- abs(D)>crit*e[[which_test]]
    reject1 <- abs(D+effect)>crit*e[[which_test]]
    if (which_test == "reml") stopifnot(all(!reject0 | null_ref),all(!reject1 | alt_ref))
    p0 <- mean(reject0)
    p1 <- mean(reject1)
    pair0 <- as.numeric(reject0)-null_ref
    pair1 <- as.numeric(reject1)-alt_ref
    data.frame(n=n, m=m, rho=rho, method=which_test, experiments=N,
      size=p0, size_mcse=rate_se(p0,N), rejection_at_delta1=p1, alt_mcse=rate_se(p1,N),
      size_minus_unit=mean(pair0), paired_size_mcse=sd(pair0)/sqrt(N),
      alt_minus_unit=mean(pair1), paired_alt_mcse=sd(pair1)/sqrt(N),
      theoretical_size=switch(which_test, naive=naive_size(n,m,rho), unit=alpha, reml=NA_real_),
      exact_power=if (which_test=="unit") exact_power(n,m,rho) else NA_real_,
      boundary=if (which_test=="reml") mean(e$boundary) else NA_real_,
      boundary_theory=if (which_test=="reml") pf((1-rho)/(1+(m-1)*rho),d,h) else NA_real_)
  }))
}
set.seed(seeds["normal"])
sim <- combine(lapply(simulation_rhos,function(rho) combine(lapply(measurements,function(m) {
  one_cell(d0$n[m],m,rho)
}))))
save_csv(sim,"normal_experiments")
print(sim[sim$rho == .2 & sim$m %in% c(1,2,5,10,20,40),
          c("m","method","size","rejection_at_delta1","theoretical_size","exact_power","boundary")],
      digits=5, row.names=FALSE)

# Heavy-tail check. Each row in the intermediate matrix is one experiment.
# Independent t(5) draws have variance 5/3 and are rescaled for each component.
# This check uses raw draws rather than the normal-projection shortcut.
heavy_cell <- function(m, rho, N = 10000L, batch = 250L) {
  n <- d0$n[m]
  stopifnot(N %% batch == 0)
  D <- se <- numeric(N)
  for (start in seq(1L,N,by=batch)) {
    units <- matrix(rt(batch*2*n,5),batch,2*n)*sqrt(S*rho*3/5)
    errors <- matrix(rt(batch*2*n*m,5),batch*2*n,m)*sqrt(S*(1-rho)*3/5)
    means <- units + matrix(rowMeans(errors), batch, 2*n)
    z0 <- means[,seq_len(n),drop=FALSE]
    z1 <- means[,n+seq_len(n),drop=FALSE]
    index <- start + seq_len(batch)-1L
    D[index] <- rowMeans(z1) - rowMeans(z0)
    A <- rowSums((z0-rowMeans(z0))^2) + rowSums((z1-rowMeans(z1))^2)
    se[index] <- sqrt(2*(A/(2*n-2))/n)
  }
  p0 <- mean(abs(D)>qt(1-alpha/2,2*n-2)*se)
  p1 <- mean(abs(D+effect)>qt(1-alpha/2,2*n-2)*se)
  data.frame(n=n, m=m, rho=rho, experiments=N, size=p0, size_mcse=rate_se(p0,N),
             power=p1, power_mcse=rate_se(p1,N), gaussian_power=exact_power(n,m,rho))
}
set.seed(seeds["heavy"])
heavy <- combine(lapply(c(.20,.90),function(rho) combine(lapply(c(1,5,10,40),heavy_cell,rho=rho))))
save_csv(heavy, "heavy_tail_check")
