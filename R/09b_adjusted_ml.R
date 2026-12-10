# =====================================================================
# Verosimilitud ajustada tipo Cox-Reid para lambda en el modelo log-log.
# Con covariables centradas, las pendientes delta son ortogonales a
# (alpha, lambda) y su informacion es a(lambda) X~'X~ (Corolario 2), de modo
# que el ajuste -1/2 log det I_dd = -(p/2) log a(lambda) + cte es explicito:
#     l_A(gamma, lambda) = l(gamma, lambda) - (p/2) log a(lambda).
# Se compara sesgo, RMSE y cobertura (Wald y perfil) con el MLE.
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(404)
loga  <- function(l) log(mom(l)$a)
dloga <- function(l) a_prime(l) / mom(l)$a   # a'(lambda)/a(lambda), forma estable (sim_functions.R)
fit_adj <- function(z, X, p, starts = c(-2, 0, 2, 6)) {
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
## perfil (ajustado o no) en lambda
prof <- function(l, z, X, g0, p) {
  o <- optim(g0, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:ncol(X)],
             method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  -o$value - p / 2 * loga(l)
}
pci <- function(lh, gh, val, z, X, p) {
  dev <- function(l) 2 * (val - prof(l, z, X, gh, p)) - qchisq(0.95, 1)
  lo <- tryCatch(uniroot(dev, c(lh - 30, lh))$root, error = function(e) -Inf)
  hi <- tryCatch(uniroot(dev, c(lh, lh + 30))$root, error = function(e) Inf)
  c(lo, hi)
}
B <- 300; res <- NULL
for (pp in c(5, 10)) for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  D <- make_design(n, pp, 0); X <- D$X; delta <- true_delta(pp, D$kc); k <- ncol(X)
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, delta))) * rtpn(n, lam)
    f0 <- fit_ll(z, X); fa <- fit_adj(z, X, pp)
    l0 <- f0$par[k + 1]; la <- fa$par[k + 1]
    if (l0 < -20 || la < -20) return(c(l0, la, rep(NA, 3)))
    se0 <- sqrt(info_inv(X, l0)[k + 1, k + 1])
    sea <- sqrt(info_inv(X, la)[k + 1, k + 1])
    ci <- pci(la, fa$par[1:k], fa$val, z, X, pp)
    c(l0, la, abs(la - lam) <= 1.96 * sea, ci[1] <= lam & lam <= ci[2], abs(l0 - lam) <= 1.96 * se0)
  }, error = function(e) rep(NA, 5)), mc.cores = 2)
  M <- do.call(rbind, r); ok <- M[, 1] > -20 & M[, 2] > -20 & !is.na(M[, 1])
  res <- rbind(res, data.frame(p = pp, lambda = lam, n = n, valid = sum(ok),
    bias_mle = mean(M[ok, 1]) - lam, bias_adj = mean(M[ok, 2]) - lam,
    medbias_mle = median(M[ok, 1]) - lam, medbias_adj = median(M[ok, 2]) - lam,
    rmse_mle = sqrt(mean((M[ok, 1] - lam)^2)), rmse_adj = sqrt(mean((M[ok, 2] - lam)^2)),
    cov_wald_adj = mean(M[ok, 3], na.rm = TRUE), cov_prof_adj = mean(M[ok, 4], na.rm = TRUE), cov_wald_mle = mean(M[ok, 5], na.rm = TRUE),
    n_err = sum(is.na(M[, 1])), div_mle = sum(M[, 1] < -20, na.rm = TRUE), div_adj = sum(M[, 2] < -20, na.rm = TRUE),
    div_adj_only = sum(M[, 2] < -20 & M[, 1] >= -20, na.rm = TRUE)))
  saveRDS(M, sprintf("/tmp/claude-0/-home-claude/8456072c-69cc-540a-aaf8-d0ef50e021d4/scratchpad/adjM_%d_%g_%d.rds", pp, lam, n))
  print(tail(res, 1), digits = 3)
}
write.csv(res, "/tmp/claude-0/-home-claude/8456072c-69cc-540a-aaf8-d0ef50e021d4/scratchpad/adjusted_likelihood_ml.csv", row.names = FALSE)
