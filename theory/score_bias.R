## Check of the score bias underlying Proposition prop:bias (Section 4.4, Proposition S7).
## With centered covariates, profiling the slopes delta at the true (alpha0, lambda0) biases the
## scores of psi = (alpha, lambda) by -(1/2) tr{ I_dd^{-1} E d_psi l_dd } + O(n^{-1/2}), that is
##   alpha:  -p (4 mu2 - lambda mu1) / (2a),      lambda:  -p mu1 / (2a).
## (Earlier versions compared the lambda score with -(p/2) a'/a, which is the gradient of the
##  expected-information penalty, not the score bias; that comparison was incorrect.)
suppressMessages(library(parallel))
source("R/sim_functions.R"); options(warn = -1)
RNGkind("L'Ecuyer-CMRG"); set.seed(5)
prof_score <- function(z, X, al, la, d0) {
  k <- ncol(X); f <- function(d) -ll_fun(c(al, d, la), z, X)
  gd <- function(d) -gr_fun(c(al, d, la), z, X)[2:k]
  o <- optim(rep(0, k - 1), f, gd, method = "BFGS", control = list(reltol = 1e-14, maxit = 5000))
  ## control variate: the score at the true parameter has mean zero, so subtracting it leaves the
  ## expectation unchanged and removes the O(n^{1/2}) noise
  gr_fun(c(al, o$par, la), z, X)[c(1, k + 1)] - gr_fun(c(al, d0, la), z, X)[c(1, k + 1)] }
B <- 2000
for (p in c(5, 10)) for (la in c(0.75, 3)) for (n in c(100, 400)) {
  D <- make_design(n, p, 0); X <- D$X; del <- true_delta(p, D$kc)
  s <- do.call(rbind, mclapply(1:B, function(b) { z <- exp(drop(X %*% c(-1, del))) * rtpn(n, la)
    prof_score(z, X, -1, la, del) }, mc.cores = 4))
  M <- mom(la)
  cat(sprintf("p=%2d lambda=%.2f n=%3d | alpha: mean %7.3f (se %.3f) target %7.3f | lambda: mean %7.3f (se %.3f) target %7.3f\n",
      p, la, n, mean(s[, 1]), sd(s[, 1]) / sqrt(B), -p * (4 * M$m2 - la * M$m1) / (2 * M$a),
      mean(s[, 2]), sd(s[, 2]) / sqrt(B), -p * M$m1 / (2 * M$a)))
}
