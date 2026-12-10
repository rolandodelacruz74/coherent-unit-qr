# =====================================================================
# Hierarchical existence classification (paper 1, Section 6 and Appendix B)
#  (i)   R(delta_E) < 2: the maximum likelihood estimator exists
#        (Theorem thm:exist-reg(iii)), whatever the numerical likelihood
#        comparison gives; if the optimizer did not find a point above
#        ell_E(delta_E), the estimator is recomputed by maximizing the profile
#        log-likelihood in lambda (interior starting values);
#  (ii)  otherwise, likelihood comparison of Remark rem:check: a computed point
#        with log-likelihood above ell_E(delta_E) + 1e-6 (optimizer output, or
#        profile on the grid LGRID) certifies existence;
#  (iii) otherwise: nonexistence indicated numerically.
# For the adjusted likelihood ell_A no analogue of (i) is available; its
# classification is numerical: optimizer and profile of ell_A on LGRID,
# compared with ell_E(delta_E) (the limit of ell_A at the boundary).
# Regenerates the data sets of Study A (17_studyA_likcrit.R), Study B
# (18_studyB_uncond.R) and of 05_inference.R (I3, I5), and checks the
# reproduction through R(delta_E).
# Output: results/simA_refit.csv, results/hier_existence_A.csv,
#         results/hier_existence_B.csv, results/hier_existence_inference.csv
# Usage (from the repository root): Rscript R/32_hier_existence.R
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
loga <- function(l) log(mom(l)$a)
## profile of ell (pen = 0) or of ell_A (pen = p) at lambda; concave in gamma for lambda <= 0
prof_at <- function(l, z, X, gE, pen = 0, gstart = NULL) {
  st <- gE; st[1] <- gE[1] - log(mom(l)$m1); best <- Inf; bp <- NULL
  for (s in c(list(st), if (!is.null(gstart)) list(gstart))) {
    o <- try(optim(s, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:ncol(X)],
                   method = "BFGS", control = list(maxit = 5000, reltol = 1e-15)), silent = TRUE)
    if (!inherits(o, "try-error") && o$value < best) { best <- o$value; bp <- o$par }
  }
  list(val = -best - pen / 2 * loga(l), g = bp)
}
## grid of Remark rem:check(b): fine over moderately negative values, extending to very negative ones
LGRID <- c(seq(-200, -40, by = 5), seq(-39, -10, by = 1), seq(-9.8, 4, by = 0.2))
grid_check <- function(z, X, e, pen = 0) {
  v <- sapply(LGRID, function(l) prof_at(l, z, X, e$coef, pen)$val)
  i <- which.max(v); list(maxgap = v[i] - e$logLik, lam = LGRID[i])
}
## interior maximizer of the profile in lambda (one-dimensional, lambda in [lo, hi])
## The profile is extremely flat near the boundary (curvature of order n|lambda|^-6), so its maximizer is
## located as the root of the profile score sum_i {w_i - mu1(lambda)} (gamma profiled out by Newton's method,
## mu1 evaluated stably, sim_functions.R), started from the maximizer of the profile values.
prof_newton <- function(l, z, X, g) { for (it in 1:200) { w <- z * exp(-drop(X %*% g))
    gr <- colSums(X * ((w - l) * w - 1)); H <- -crossprod(X, X * (w * (2 * w - l)))
    step <- solve(H, gr); g <- g - step; if (max(abs(step)) < 1e-15 * (1 + max(abs(g)))) break }; g }
refit_prof <- function(z, X, e, pen = 0, lo = -3000, hi = 6) {
  f <- function(u) prof_at(-exp(u), z, X, e$coef, pen)$val   # lambda = -exp(u) < 0
  o <- optimize(f, c(log(1e-3), log(-lo)), maximum = TRUE, tol = 1e-10)
  l <- -exp(o$maximum)
  if (pen == 0) {
    gst <- function(l) { g <- e$coef; g[1] <- g[1] - log(mom(l)$m1); prof_newton(l, z, X, g) }
    S <- function(l) sum(z * exp(-drop(X %*% gst(l))) - mom(l)$m1)
    a <- l * 1.25; b <- l / 1.25; it <- 0
    while ((S(a) <= 0 || S(b) >= 0) && it < 30) { a <- a * 1.25; b <- b / 1.25; it <- it + 1 }
    if (S(a) > 0 && S(b) < 0) l <- uniroot(S, c(a, b), tol = 1e-13)$root
  }
  pr <- prof_at(l, z, X, e$coef, pen)
  if (pen == 0) pr$g <- gst(l)
  list(lam = l, val = ll_fun(c(pr$g, l), z, X) - pen / 2 * loga(l), g = pr$g, gap = ll_fun(c(pr$g, l), z, X) - pen / 2 * loga(l) - e$logLik)
}
## lambda solving m2/m1^2 = R for W ~ TPN(1, lambda) (homogeneous moment equation)

## ---------------- Study A ----------------
RNGkind("L'Ecuyer-CMRG"); set.seed(101)
cells <- rbind(expand.grid(p = 1, rho = 0, lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)),
               expand.grid(p = c(5, 10), rho = c(0, 0.5, 0.8), lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)))
OA <- readRDS("results/simA_reps.rds"); HA <- NULL; RF <- NULL
for (k in seq_len(nrow(cells))) {
  if (k == 14) set.seed(101 + 14)
  cl <- cells[k, ]; D <- make_design(cl$n, cl$p, cl$rho); X <- D$X; delta <- true_delta(cl$p, D$kc)
  Z <- mclapply(1:500, function(b) exp(drop(X %*% c(-1, delta))) * rtpn(cl$n, cl$lambda), mc.cores = 2)
  M <- OA[[k]]$M; K <- ncol(X) + 1
  Rr <- sapply(Z, function(z) R_exp(z, X)); stopifnot(max(abs(Rr - M[, "R"])) < 1e-10)
  lik <- M[, "ll"] > M[, "llE"] + 1e-6
  for (i in which(Rr >= 2 & !lik)) { e <- exp_fit(Z[[i]], X); g <- grid_check(Z[[i]], X, e)
    HA <- rbind(HA, data.frame(cell = k, cl, rep = i, R = Rr[i], opt_gap = M[i, "ll"] - M[i, "llE"], grid_gap = g$maxgap,
                               class = if (g$maxgap > 1e-6) "lik" else "nonex_num")) }
  ## R < 2: refit when the optimizer stopped below ell_E + 1e-6, and for the data set of cell 1
  ## whose BFGS fit stopped at lambda-hat < -50 (flat profile, interior maximizer at -36.1)
  for (i in which(Rr < 2 & (!lik | M[, K] < -50))) { e <- exp_fit(Z[[i]], X); r <- refit_prof(Z[[i]], X, e)
    th <- c(r$g, r$lam); se <- suppressWarnings(sqrt(diag(info_inv(X, r$lam))))
    RF <- rbind(RF, data.frame(cell = k, cl, rep = i, R = Rr[i], opt_lam = M[i, K], opt_gap = M[i, "ll"] - M[i, "llE"],
      refit_gap = r$gap, maxgrad = max(abs(gr_fun(th, Z[[i]], X))), lam_refit = r$lam,
      est = paste(sprintf("%.10g", th), collapse = ";"), se = paste(sprintf("%.10g", se), collapse = ";"))) }
}
write.csv(HA, "results/hier_existence_A.csv", row.names = FALSE)
write.csv(RF, "results/simA_refit.csv", row.names = FALSE)
cat("Study A: R>=2:", sum(sapply(OA, function(o) sum(o$M[, "R"] >= 2))), " certified by grid:", sum(HA$class == "lik"),
    " nonexistence indicated numerically:", sum(HA$class == "nonex_num"), "\n"); print(RF, digits = 5)

## ---------------- Study B ----------------
RNGkind("L'Ecuyer-CMRG"); set.seed(404); OB <- readRDS("results/simB_adj_reps.rds"); HB <- NULL; j <- 0
for (pp in c(5, 10)) for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  j <- j + 1; D <- make_design(n, pp, 0); X <- D$X; delta <- true_delta(pp, D$kc)
  Z <- mclapply(1:300, function(b) exp(drop(X %*% c(-1, delta))) * rtpn(n, lam), mc.cores = 2)
  M <- OB[[j]]$M; stopifnot(max(abs(sapply(Z, function(z) R_exp(z, X)) - M[, "R"])) < 1e-10)
  ex0 <- M[, "ll0"] > M[, "llE"] + 1e-6; exa <- M[, "lla"] > M[, "llE"] + 1e-6
  for (i in which(!ex0 | !exa)) { e <- exp_fit(Z[[i]], X)
    g0 <- if (!ex0[i] && M[i, "R"] >= 2) grid_check(Z[[i]], X, e, 0)$maxgap else NA
    ga <- grid_check(Z[[i]], X, e, pp)$maxgap
    HB <- rbind(HB, data.frame(p = pp, lambda = lam, n = n, rep = i, R = M[i, "R"],
      ml_class = if (M[i, "R"] < 2) "thm" else if (ex0[i] || g0 > 1e-6) "lik" else "nonex_num",
      ml_grid_gap = g0, adj_opt_gap = M[i, "lla"] - M[i, "llE"], adj_grid_gap = ga,
      adj_class = if (exa[i] || ga > 1e-6) "lik" else "nonex_num")) }
}
write.csv(HB, "results/hier_existence_B.csv", row.names = FALSE)
cat("Study B: ML nonexistence indicated numerically:", sum(HB$ml_class == "nonex_num"), "(all with R>=2:", all(HB$R[HB$ml_class == "nonex_num"] >= 2), ")\n")
cat("Study B: adjusted nonexistence indicated numerically:", sum(HB$adj_class == "nonex_num"), "; max grid gap of ell_A:", max(HB$adj_grid_gap), "\n")
print(table(HB$p, HB$lambda, HB$n, HB$adj_class)[, , , "nonex_num"])

## ---------------- 05_inference.R: I3 and I5 (delta-method coverage) ----------------
RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(20261030)
n <- 200; X <- cbind(1, rnorm(n), rbinom(n, 1, 0.4)); gam <- c(-0.5, 0.4, -0.3)
for (l in c(-1, 0.75, 3)) for (b in 1:200) z <- exp(drop(X %*% gam)) * rtpn(n, l)
Xc <- cbind(1, scale(X[, 2], scale = FALSE), X[, 3] - mean(X[, 3])); HI <- NULL
for (l in c(-1, 0.75, 3)) { zz <- replicate(400, exp(drop(Xc %*% gam)) * rtpn(n, l), simplify = FALSE)
  for (z in zz) { e <- exp_fit(z, Xc); if (e$R >= 2) HI <- rbind(HI, data.frame(study = "I3", lambda = l, n = n, R = e$R, grid_gap = grid_check(z, Xc, e)$maxgap)) } }
n2 <- 500; x2 <- rnorm(n2); X2 <- cbind(1, x2 - mean(x2)); for (b in 1:400) z <- exp(drop(X2 %*% c(-0.5, 0.4))) * rtpn(n2, 0.75)
for (l in c(-1, 0.75, 3)) for (nn in c(50, 200)) {
  x <- rnorm(nn); Xs <- cbind(1, x - mean(x))
  zz <- replicate(500, exp(drop(Xs %*% c(-1, 0.5))) * rtpn(nn, l), simplify = FALSE)
  for (z in zz) { e <- exp_fit(z, Xs); f <- fit_ll(z, Xs)
    if (e$R >= 2 || f$logLik <= e$logLik + 1e-6)
      HI <- rbind(HI, data.frame(study = "I5", lambda = l, n = nn, R = e$R, grid_gap = if (e$R >= 2) grid_check(z, Xs, e)$maxgap else NA)) } }
write.csv(HI, "results/hier_existence_inference.csv", row.names = FALSE); print(HI, digits = 4)
