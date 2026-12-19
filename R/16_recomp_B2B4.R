## Recompute Section S6.15 (intervals for lambda based on l) and Section S6.10 (observed-information adjustment)
## on exactly the data sets of Study B (script 09b_adjusted_ml.R, seed 404, mc.cores = 2),
## by reproducing its RNG sequence: same make_design calls and mclapply calls in the same order.
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(404)
SCR <- "results/recomp/"; dir.create(SCR, showWarnings = FALSE, recursive = TRUE)
loga  <- function(l) log(mom(l)$a)
dloga <- function(l) a_prime(l) / mom(l)$a   # a'(lambda)/a(lambda), forma estable (sim_functions.R)
fit_adj <- function(z, X, p, starts = c(-2, 0, 2, 6)) {     # as in 09b
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL; k <- ncol(X)
  obj <- function(t) -(ll_fun(t, z, X) - p / 2 * loga(t[k + 1]))
  grd <- function(t) { g <- -gr_fun(t, z, X); g[k + 1] <- g[k + 1] + p / 2 * dloga(t[k + 1]); g }
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, obj, grd, method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, val = -best$value)
}
## profile CI based on l (as in 07_profile_ci.R)
prof_ll <- function(l, z, X, g0) {
  o <- optim(g0, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:ncol(X)],
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)); -o$value }
prof_ci <- function(par, val, z, X, crit = qchisq(0.95, 1)) {
  k <- ncol(X); lh <- par[k + 1]; gh <- par[1:k]
  dev <- function(l) 2 * (val - prof_ll(l, z, X, gh)) - crit
  lo <- tryCatch(uniroot(dev, c(lh - 30, lh), extendInt = "no")$root, error = function(e) -Inf)
  hi <- tryCatch(uniroot(dev, c(lh, lh + 30), extendInt = "no")$root, error = function(e) Inf)
  c(lo, hi) }
## observed-information Cox--Reid adjusted profile (as in theory/obs_adj.R)
dhat <- function(al, la, z, X, d0) {
  k <- ncol(X)
  o <- optim(d0, function(d) -ll_fun(c(al, d, la), z, X), function(d) -gr_fun(c(al, d, la), z, X)[2:k],
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-13))
  list(d = o$par, ll = -o$value) }
crprof <- function(psi, z, X, d0) {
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
  o <- optim(o$par, f, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-12))
  c(lambda = o$par[2], ok = o$value < 1e9) }

DO_OBS <- as.logical(Sys.getenv("DO_OBS", "TRUE")); NMAX <- as.integer(Sys.getenv("NMAX", "200"))
B <- 300
for (pp in c(5, 10)) for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  D <- make_design(n, pp, 0); X <- D$X; delta <- true_delta(pp, D$kc); k <- ncol(X)
  if (pp == 5 || file.exists(sprintf("%sM_%d_%g_%d.rds", SCR, pp, lam, n))) { invisible(mclapply(1:B, function(b) NULL, mc.cores = 2)); next }
  t0 <- Sys.time()
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, delta))) * rtpn(n, lam)
    f0 <- fit_ll(z, X); fa <- fit_adj(z, X, pp)
    l0 <- f0$par[k + 1]; la <- fa$par[k + 1]
    out <- c(ml = l0, adj = la, we = NA, wo = NA, pr = NA, obs = NA, obsok = NA)
    if (l0 >= -20) {
      se_e <- sqrt(info_inv(X, l0)[k + 1, k + 1])
      H <- -numDeriv::jacobian(function(t) gr_fun(t, z, X), f0$par); se_o <- sqrt(solve(H)[k + 1, k + 1])
      ci <- prof_ci(f0$par, f0$logLik, z, X)
      out[3:5] <- c(abs(l0 - lam) <= 1.96 * se_e, abs(l0 - lam) <= 1.96 * se_o, ci[1] <= lam & lam <= ci[2])
    }
    if (DO_OBS && n <= NMAX) {
      st <- f0$par; if (st[k + 1] < -20) st[k + 1] <- 0
      oA <- fit_obs(z, X, st); out[6:7] <- oA
    }
    out
  }, error = function(e) rep(NA, 7)), mc.cores = 2)
  M <- do.call(rbind, r)
  saveRDS(M, sprintf("%sM_%d_%g_%d.rds", SCR, pp, lam, n))
  cat(sprintf("p=%d lambda=%g n=%d done in %.1f min, errors %d\n", pp, lam, n,
              as.numeric(difftime(Sys.time(), t0, units = "mins")), sum(is.na(M[, 1]))))
}
