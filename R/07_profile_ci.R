# =====================================================================
# Intervalos para lambda en muestras pequenas: Wald (informacion
# esperada), Wald (informacion observada) y verosimilitud perfil.
# Celdas dificiles del estudio A: p = 10, rho = 0, n in {50, 100, 200}.
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(303)
prof_ll <- function(l, z, X, g0) {           # perfil en lambda: maximiza en gamma
  o <- optim(g0, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:ncol(X)],
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  list(ll = -o$value, g = o$par)
}
prof_ci <- function(f, z, X, crit = qchisq(0.95, 1)) {
  k <- ncol(X); lh <- f$par[k + 1]; gh <- f$par[1:k]
  dev <- function(l) 2 * (f$logLik - prof_ll(l, z, X, gh)$ll) - crit
  lo <- tryCatch(uniroot(dev, c(lh - 30, lh), extendInt = "no")$root, error = function(e) -Inf)
  hi <- tryCatch(uniroot(dev, c(lh, lh + 30), extendInt = "no")$root, error = function(e) Inf)
  c(lo, hi)
}
B <- 300; res <- NULL
for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  D <- make_design(n, 10, 0); X <- D$X; delta <- true_delta(10, D$kc)
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, delta))) * rtpn(n, lam); f <- fit_ll(z, X); k <- ncol(X)
    lh <- f$par[k + 1]; if (lh < -20) return(rep(NA, 3))
    se_e <- sqrt(info_inv(X, lh)[k + 1, k + 1])
    H <- -numDeriv::jacobian(function(t) gr_fun(t, z, X), f$par); se_o <- sqrt(solve(H)[k + 1, k + 1])
    ci <- prof_ci(f, z, X)
    c(abs(lh - lam) <= 1.96 * se_e, abs(lh - lam) <= 1.96 * se_o, ci[1] <= lam & lam <= ci[2])
  }, error = function(e) rep(NA, 3)), mc.cores = 2)
  M <- do.call(rbind, r)
  res <- rbind(res, data.frame(lambda = lam, n = n, valid = sum(!is.na(M[, 1])),
                               wald_expected = mean(M[, 1], na.rm = TRUE), wald_observed = mean(M[, 2], na.rm = TRUE),
                               profile = mean(M[, 3], na.rm = TRUE)))
  print(tail(res, 1))
}
write.csv(res, "results/profile_ci_lambda.csv", row.names = FALSE)
