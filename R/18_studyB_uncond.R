# =====================================================================
# Study B (paper 1) on exactly the data sets of 09b_adjusted_ml.R
# (seed 404, same make_design / mclapply sequence, mc.cores = 2), with
#  (i)  existence of the ML and adjusted estimators classified by the
#       likelihood criterion: sup ell > ell_E(delta_E) + 1e-6 and
#       sup ell_A > ell_E(delta_E) + 1e-6 (the boundary value of ell_A is
#       ell_E because log a(lambda) -> 0 as lambda -> -Inf);
#  (ii) sensitivity of the classification to a lower bound on lambda
#       (L-BFGS-B with lambda >= -20 and lambda >= -60);
#  (iii) unconditional performance over ALL replicates under a declared
#       rule (see summary section).
# Usage (from the repository root): Rscript R/18_studyB_uncond.R
# NOTE: hierarchical classification and profile-grid checks of these data sets
# (ML: R(delta_E) < 2 first; adjusted: numerical only) in 32_hier_existence.R.
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
loga  <- function(l) log(mom(l)$a)
dloga <- function(l) a_prime(l) / mom(l)$a   # a'(lambda)/a(lambda), forma estable (sim_functions.R)
fit_adj <- function(z, X, p, starts = c(-2, 0, 2, 6), L = NULL) {   # as in 09b; optional lower bound L
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL; k <- ncol(X)
  obj <- function(t) -(ll_fun(t, z, X) - p / 2 * loga(t[k + 1]))
  grd <- function(t) { g <- -gr_fun(t, z, X); g[k + 1] <- g[k + 1] + p / 2 * dloga(t[k + 1]); g }
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- if (is.null(L)) try(optim(st, obj, grd, method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
         else try(optim(st, obj, grd, method = "L-BFGS-B", lower = c(rep(-Inf, k), L),
                        control = list(maxit = 3000, factr = 10)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, val = -best$value)
}
fit_box <- function(z, X, L, starts = c(-2, 0, 2, 6)) {     # ML with lower bound L on lambda
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL; k <- ncol(X)
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, function(t) -ll_fun(t, z, X), function(t) -gr_fun(t, z, X), method = "L-BFGS-B",
                   lower = c(rep(-Inf, k), L), control = list(maxit = 3000, factr = 10)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  c(lam = unname(best$par[k + 1]), ll = -best$value)
}
## profile of ell (pen = 0) or ell_A (pen = p) at lambda; two starting values
prof <- function(l, z, X, gfit, gE, pen) {
  st2 <- gE; st2[1] <- gE[1] - log(mom(l)$m1)
  best <- Inf
  for (st in list(gfit, st2)) {
    o <- try(optim(st, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:ncol(X)],
                   method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && o$value < best) best <- o$value
  }
  -best - pen / 2 * loga(l)
}
## profile interval with sup = max(attained value, ell_E); unbounded to the left
## when 2 (sup - ell_E) <= chi2 quantile (the profile tends to ell_E as lambda -> -Inf)
prof_int <- function(sup, lh, gfit, gE, llE, z, X, pen, crit = qchisq(0.95, 1)) {
  dev <- function(l) 2 * (sup - prof(l, z, X, gfit, gE, pen)) - crit
  if (2 * (sup - llE) <= crit) lo <- -Inf else {
    a <- lh - 2; while (dev(a) < 0 && a > lh - 200) a <- a - 4
    lo <- if (dev(a) < 0) -Inf else uniroot(dev, c(a, lh))$root
  }
  b <- max(lh, -40) + 2; while (dev(b) < 0 && b < 100) b <- b + 4
  start <- max(lh, -40)
  hi <- if (dev(b) < 0) Inf else if (dev(start) >= 0) start else uniroot(dev, c(start, b))$root
  c(lo, hi)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(404)
B <- as.integer(Sys.getenv("BREPS", "300")); OUT <- list(); t0 <- Sys.time()
PS <- eval(parse(text = Sys.getenv("PSET", "c(5, 10)")))
for (pp in PS) for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  D <- make_design(n, pp, 0); X <- D$X; delta <- true_delta(pp, D$kc); k <- ncol(X)
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, delta))) * rtpn(n, lam)
    f0 <- fit_ll(z, X); fa <- fit_adj(z, X, pp); e <- exp_fit(z, X)
    l0 <- f0$par[k + 1]; la <- fa$par[k + 1]
    ex0 <- f0$logLik > e$logLik + 1e-6; exa <- fa$val > e$logLik + 1e-6
    se0 <- if (ex0) sqrt(info_inv(X, l0)[k + 1, k + 1]) else NA
    sea <- if (exa) sqrt(info_inv(X, la)[k + 1, k + 1]) else NA
    ci0 <- prof_int(max(f0$logLik, e$logLik), l0, f0$par[1:k], e$coef, e$logLik, z, X, 0)
    cia <- prof_int(max(fa$val, e$logLik), la, fa$par[1:k], e$coef, e$logLik, z, X, pp)
    ## sensitivity to a lower bound on lambda
    b0 <- c(fit_box(z, X, -20)["ll"], fit_box(z, X, -60)["ll"])
    ba <- c(fit_adj(z, X, pp, L = -20)$val, fit_adj(z, X, pp, L = -60)$val)
    c(l0 = l0, la = la, ll0 = f0$logLik, lla = fa$val, llE = e$logLik, R = e$R, se0 = se0, sea = sea,
      ci0 = ci0, cia = cia, b0 = b0, ba = ba)
  }, error = function(err) rep(NA, 16)), mc.cores = 2)
  M <- do.call(rbind, r)
  colnames(M) <- c("l0", "la", "ll0", "lla", "llE", "R", "se0", "sea", "ci0lo", "ci0hi", "cialo", "ciahi",
                   "b0_20", "b0_60", "ba_20", "ba_60")
  OUT[[length(OUT) + 1]] <- list(p = pp, lambda = lam, n = n, M = M)
  cat(sprintf("p=%d lambda=%g n=%d  errors %d  %.1f min\n", pp, lam, n, sum(is.na(M[, 1])),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
saveRDS(OUT, Sys.getenv("OUTF", "results/simB_adj_reps.rds"))
cat("total time", as.numeric(difftime(Sys.time(), t0, units = "mins")), "min\n")
