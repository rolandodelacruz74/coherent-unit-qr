# =====================================================================
# Polishing of the estimates of Studies A and B (Sections S4.1 and S6.5).
# BFGS with reltol 1e-12 can stop short of the maximizer when R(delta_E) is
# close to 2 and lambda-hat is very negative (flat profile log-likelihood).
# Every estimate of an existing estimator (hierarchical classification of
# 32_hier_existence.R, unchanged) is refined, starting from the stored
# estimate, by Newton's method with the analytic observed information (stable
# moment functions of sim_functions.R) and step halving, until
# max|score| < 1e-10; if Newton stalls, the root of the profile score in
# lambda (slopes and intercept profiled out by Newton's method) is used.
# The refined estimate is accepted only if the objective (ell, or ell_A for the
# adjusted estimator) does not decrease (tolerance 1e-12 max(1, |ell|)).
# Data sets are regenerated with the seeds of 17_studyA_likcrit.R and
# 18_studyB_uncond.R and checked through R(delta_E).
# Output: results/simA_polished.rds (used by 21_studyA_tables.R),
#         results/simB_adj_reps_polished.rds (used by 20, 23, 24).
# Study B: Wald standard errors (expected and observed information) are
# recomputed at the polished estimates, and the profile-interval coverage
# indicators are recomputed as 2{sup - ell*(lambda_0)} <= chi2_1(0.95) with
# the polished suprema; they agree with the stored interval endpoints in all
# replicates, which are therefore kept.
# The delta-method study (05_inference.R, I3 and I5) applies the same
# refinement within the script (fit_hier).
# Usage (from the repository root): Rscript R/33_polish_estimates.R  (about 2 min)
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R"); source("R/polish_functions.R")
O <- readRDS("results/simA_reps.rds"); RF <- read.csv("results/simA_refit.csv")
CELLS <- eval(parse(text = Sys.getenv("CELLS", "1:84")))
RNGkind("L'Ecuyer-CMRG"); set.seed(101)
cells <- rbind(expand.grid(p = 1, rho = 0, lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)),
               expand.grid(p = c(5, 10), rho = c(0, 0.5, 0.8), lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)))
P <- vector("list", 84); t0 <- Sys.time()
for (k in seq_len(nrow(cells))) {
  if (k == 14) set.seed(101 + 14)
  cl <- cells[k, ]; D <- make_design(cl$n, cl$p, cl$rho); X <- D$X; delta <- true_delta(cl$p, D$kc)
  Z <- mclapply(1:500, function(b) exp(drop(X %*% c(-1, delta))) * rtpn(cl$n, cl$lambda), mc.cores = 2)
  if (!(k %in% CELLS)) next
  M <- O[[k]]$M; K <- ncol(X) + 1; stopifnot(max(abs(X - O[[k]]$X)) == 0)
  est <- M[, 1:K, drop = FALSE]
  for (r in which(RF$cell == k)) est[RF$rep[r], ] <- as.numeric(strsplit(RF$est[r], ";")[[1]])
  todo <- which(M[, "R"] < 2 | M[, "ll"] > M[, "llE"] + 1e-6)
  res <- mclapply(todo, function(i) { z <- Z[[i]]; stopifnot(abs(R_exp(z, X) - M[i, "R"]) < 1e-10)
    p <- polish(est[i, ], z, X); c(p$th, p$f, p$f0, p$maxg, p$maxg0, p$acc, p$meth == "profile") }, mc.cores = 2)
  R <- do.call(rbind, res)
  P[[k]] <- list(cell = cl, rep = todo, est_old = est[todo, , drop = FALSE], est = R[, 1:K, drop = FALSE],
                 ll = R[, K + 1], ll_old = R[, K + 2], maxg = R[, K + 3], maxg_old = R[, K + 4], acc = R[, K + 5], prof = R[, K + 6])
  d <- abs(R[, K] - est[todo, K])
  cat(sprintf("[%2d] %s  polished %d  not acc %d  profile %d  max|g| %.1e  max dlam %.2e  max dll %.2e  %.1f min\n", k,
    paste(unlist(cl), collapse = " "), length(todo), sum(R[, K + 5] == 0), sum(R[, K + 6]), max(R[, K + 3]), max(d),
    max(R[, K + 1] - R[, K + 2]), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
saveRDS(P, "results/simA_polished.rds")

## ---------------- Study B ----------------
## observed information) and profile-interval coverage indicators at the true lambda with the polished suprema.
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R"); source("R/polish_functions.R")
crit <- qchisq(0.95, 1)
inner_safe <- function(l, z, X, g) { gg <- inner_g(l, z, X, g); w <- z * exp(-drop(X %*% gg))
  if (max(abs(colSums(X * ((w - l) * w - 1)))) > 1e-8) {
    o <- optim(g, function(t) -ll_fun(c(t, l), z, X), function(t) -gr_fun(c(t, l), z, X)[1:ncol(X)], method = "BFGS",
               control = list(maxit = 5000, reltol = 1e-15)); gg <- inner_g(l, z, X, o$par) }
  gg }
RNGkind("L'Ecuyer-CMRG"); set.seed(404); OB <- readRDS("results/simB_adj_reps.rds"); j <- 0; PB <- list(); t0 <- Sys.time()
for (pp in c(5, 10)) for (lam in c(-1, 0.75, 3)) for (n in c(50, 100, 200)) {
  j <- j + 1; D <- make_design(n, pp, 0); X <- D$X; delta <- true_delta(pp, D$kc); k <- ncol(X)
  Z <- mclapply(1:300, function(b) exp(drop(X %*% c(-1, delta))) * rtpn(n, lam), mc.cores = 2)
  M <- OB[[j]]$M; stopifnot(max(abs(sapply(Z, function(z) R_exp(z, X)) - M[, "R"])) < 1e-10)
  ex0 <- M[, "ll0"] > M[, "llE"] + 1e-6; exa <- M[, "lla"] > M[, "llE"] + 1e-6
  res <- mclapply(1:300, function(i) { z <- Z[[i]]; e <- exp_fit(z, X)
    g_at <- function(l, g = NULL) { if (is.null(g)) { g <- e$coef; g[1] <- g[1] - log(tpn_q(l)[, "m1"]) }; inner_safe(l, z, X, g) }
    out <- rep(NA_real_, 16)
    names(out) <- c("l0", "ll0", "g0", "acc0", "la", "lla", "ga", "acca", "se0", "sea", "seo0", "pr0", "pra", "unb0", "unba", "d0")
    th0 <- NULL; tha <- NULL
    if (ex0[i]) { st <- c(g_at(M[i, "l0"]), M[i, "l0"]); p <- polish(st, z, X)
      acc <- p$f >= M[i, "ll0"] - 1e-9; th0 <- if (acc) p$th else st
      out[c("l0", "ll0", "g0", "acc0")] <- c(th0[k + 1], ll_fun(th0, z, X), max(abs(score_fun(th0, z, X))), acc)
      out["se0"] <- sqrt(info_inv(X, th0[k + 1])[k + 1, k + 1])
      out["seo0"] <- sqrt(solve(-hess_fun(th0, z, X))[k + 1, k + 1]) }
    if (exa[i]) { st <- c(g_at(M[i, "la"]), M[i, "la"]); p <- polish(st, z, X, pp)
      acc <- p$f >= M[i, "lla"] - 1e-9; tha <- if (acc) p$th else st
      out[c("la", "lla", "ga", "acca")] <- c(tha[k + 1], obj_fun(tha, z, X, pp), max(abs(score_fun(tha, z, X, pp))), acc)
      out["sea"] <- sqrt(info_inv(X, tha[k + 1])[k + 1, k + 1]) }
    ## profile at the true lambda (gamma by Newton from the boundary-fit start or from the fitted gamma)
    gt <- g_at(lam, if (!is.null(th0)) th0[1:k] else NULL); pt <- ll_fun(c(gt, lam), z, X)
    gt2 <- g_at(lam); pt2 <- ll_fun(c(gt2, lam), z, X); pt <- max(pt, pt2)
    s0 <- max(if (ex0[i]) out["ll0"] else -Inf, e$logLik); sa <- max(if (exa[i]) out["lla"] else -Inf, e$logLik)
    out["pr0"] <- 2 * (s0 - pt) <= crit; out["pra"] <- 2 * (sa - (pt - pp / 2 * log(mom(lam)$a))) <= crit
    out["unb0"] <- 2 * (s0 - e$logLik) <= crit; out["unba"] <- 2 * (sa - e$logLik) <= crit; out["d0"] <- abs(pt - pt2)
    out }, mc.cores = 2)
  R <- do.call(rbind, res)
  PB[[j]] <- list(p = pp, lambda = lam, n = n, P = R)
  cat(sprintf("p=%d lam=%g n=%d  ML: max|g| %.1e notacc %d max|dl| %.2e max dll %.1e | adj: max|g| %.1e notacc %d max|dl| %.2e | prof cov changes %d %d  %.1f min\n",
    pp, lam, n, max(R[ex0, "g0"]), sum(R[ex0, "acc0"] == 0), max(abs(R[ex0, "l0"] - M[ex0, "l0"])), max(R[ex0, "ll0"] - M[ex0, "ll0"]),
    max(R[exa, "ga"]), sum(R[exa, "acca"] == 0), max(abs(R[exa, "la"] - M[exa, "la"])),
    sum(R[, "pr0"] != (M[, "ci0lo"] <= lam & lam <= M[, "ci0hi"])), sum(R[, "pra"] != (M[, "cialo"] <= lam & lam <= M[, "ciahi"])),
    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}


OB <- readRDS("results/simB_adj_reps.rds"); NB <- OB
for (j in seq_along(OB)) { M <- OB[[j]]$M; R <- PB[[j]]$P; lam <- OB[[j]]$lambda
  ex0 <- M[, "ll0"] > M[, "llE"] + 1e-6; exa <- M[, "lla"] > M[, "llE"] + 1e-6
  stopifnot(all(!is.na(R[ex0, "l0"])), all(!is.na(R[exa, "la"])))
  M[ex0, c("l0", "ll0", "se0")] <- R[ex0, c("l0", "ll0", "se0")]; M[exa, c("la", "lla", "sea")] <- R[exa, c("la", "lla", "sea")]
  ## checks: profile coverage and left-unboundedness from the polished suprema agree with the stored intervals
  c0 <- M[, "ci0lo"] <= lam & lam <= M[, "ci0hi"]; ca <- M[, "cialo"] <= lam & lam <= M[, "ciahi"]
  cat(sprintf("p=%d lam=%g n=%d  prof cov diff ML %d adj %d; left-unb diff ML %d adj %d; max|dlam| ML %.2e adj %.2e\n", OB[[j]]$p, lam, OB[[j]]$n,
    sum(R[, "pr0"] != c0), sum(R[, "pra"] != ca), sum(R[, "unb0"] != is.infinite(M[, "ci0lo"])), sum(R[, "unba"] != is.infinite(M[, "cialo"])),
    max(abs(M[, "l0"] - OB[[j]]$M[, "l0"])), max(abs(M[, "la"] - OB[[j]]$M[, "la"]))))
  NB[[j]]$M <- M; NB[[j]]$P <- R }
saveRDS(NB, "results/simB_adj_reps_polished.rds")
