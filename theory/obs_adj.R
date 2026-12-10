## Shape estimators in the UTPN log-log model with p = 10 centered covariates (design of Study A, rho = 0):
##   ML   : maximum likelihood;
##   expA : maximizer of l_A = l - (p/2) log a(lambda)   (expected-information Cox--Reid adjustment, eq:adjusted);
##   obsA : maximizer over psi = (alpha, lambda) of the Cox--Reid adjusted profile log-likelihood with the
##          observed information,  l(psi, dhat_psi) - (1/2) log det j_dd(psi, dhat_psi),
##          j_dd = sum_i xt_i xt_i' (2 w_i^2 - lambda w_i)  (no truncation of the weights).
## Where j_dd(psi, dhat_psi) is not positive definite the adjusted profile is undefined and is set to -Inf.
## Exclusion rule: a replicate is excluded if any of the three estimates of lambda is below -20 (divergence)
## or if an optimization fails; the number of retained replicates is reported.
## (Earlier versions maximized l - (1/2) log det over all parameters jointly and truncated the weights
##  2w^2 - lambda w at 1e-12; that criterion is neither the Cox--Reid adjustment nor based on j_dd.)
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R"); RNGkind("L'Ecuyer-CMRG"); set.seed(77)
loga <- function(l) log(mom(l)$a)
dhat <- function(al, la, z, X, d0) {          # slopes maximizing l for fixed (alpha, lambda)
  k <- ncol(X)
  o <- optim(d0, function(d) -ll_fun(c(al, d, la), z, X), function(d) -gr_fun(c(al, d, la), z, X)[2:k],
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-13))
  list(d = o$par, ll = -o$value) }
crprof <- function(psi, z, X, d0) {           # Cox--Reid adjusted profile with observed information
  al <- psi[1]; la <- psi[2]; Xt <- X[, -1, drop = FALSE]
  r <- dhat(al, la, z, X, d0)
  w <- z * exp(-drop(X %*% c(al, r$d)))
  J <- crossprod(Xt, Xt * (2 * w^2 - la * w))
  ev <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 0) return(list(val = -Inf, d = r$d))
  list(val = r$ll - 0.5 * sum(log(ev)), d = r$d) }
fit_obs <- function(z, X, start) {
  k <- ncol(X); d0 <- start[2:k]
  f <- function(psi) { v <- crprof(psi, z, X, d0)$val; if (is.finite(v)) -v else 1e10 }
  o <- optim(start[c(1, k + 1)], f, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-12))
  o <- optim(o$par, f, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-12))   # restart
  c(lambda = o$par[2], ok = o$value < 1e9) }
fit_exp <- function(z, X, start, p) {
  k <- ncol(X)
  o <- optim(start, function(t) -(ll_fun(t, z, X) - p / 2 * loga(t[k + 1])), method = "BFGS",
             control = list(maxit = 5000, reltol = 1e-12))
  o$par[k + 1] }
B <- as.integer(Sys.getenv("NREP", "300")); p <- 10
for (la in c(0.75, 3)) for (n in c(50, 100)) {
  D <- make_design(n, p, 0); X <- D$X; del <- true_delta(p, D$kc); k <- ncol(X)
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, del))) * rtpn(n, la)
    f0 <- fit_ll(z, X)$par
    st <- f0; if (st[k + 1] < -20) st[k + 1] <- 0
    eA <- fit_exp(z, X, st, p); oA <- fit_obs(z, X, st)
    c(ml = f0[k + 1], expA = eA, obsA = unname(oA["lambda"]), ok = unname(oA["ok"])) },
    error = function(e) rep(NA, 4)), mc.cores = 2)
  M <- do.call(rbind, r)
  keep <- complete.cases(M) & M[, 4] == 1 & M[, 1] > -20 & M[, 2] > -20 & M[, 3] > -20
  E <- M[keep, 1:3, drop = FALSE]
  cat(sprintf("lambda=%.2f n=%3d retained=%d/%d | bias ML=%.3f expA=%.3f obsA=%.3f | rmse ML=%.3f expA=%.3f obsA=%.3f\n",
      la, n, sum(keep), B, mean(E[, 1]) - la, mean(E[, 2]) - la, mean(E[, 3]) - la,
      sqrt(mean((E[, 1] - la)^2)), sqrt(mean((E[, 2] - la)^2)), sqrt(mean((E[, 3] - la)^2))))
  cat(sprintf("    excluded: ML<-20: %d, expA<-20: %d, obsA<-20: %d, obsA failed: %d, error: %d\n",
      sum(M[, 1] < -20, na.rm = TRUE), sum(M[, 2] < -20, na.rm = TRUE), sum(M[, 3] < -20, na.rm = TRUE),
      sum(M[, 4] == 0, na.rm = TRUE), sum(!complete.cases(M))))
}
