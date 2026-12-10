# =====================================================================
# Study A (paper 1) recomputed with per-replicate output, to classify
# nonexistence of the maximum likelihood estimator by the likelihood
# criterion  ell(fit) > ell_E(delta_E) + 1e-6  (Theorem thm:exist-reg),
# instead of lambda-hat < -20.
# Reproduces the RNG sequence of 06_simulation.R (study "A"): seed 101 for
# cells 1-13, then the run was resumed at cell 14 with set.seed(101 + 14).
# The reproduction is checked against results/simA.csv (old criterion).
# Sensitivity to the optimizer: refit with L-BFGS-B and lower bounds
# lambda >= -20 and lambda >= -60, and compare the classification.
# Usage (from the repository root): Rscript R/17_studyA_likcrit.R
# NOTE: the paper uses the hierarchical classification of 32_hier_existence.R
# (R(delta_E) < 2 first, then this likelihood comparison, then a profile grid);
# the tables are produced by 21_studyA_tables.R (results/simA_final.csv).
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
NC <- 2
fit_box <- function(z, X, L, starts = c(-2, 0, 2, 6)) {
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL; k <- ncol(X)
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, function(t) -ll_fun(t, z, X), function(t) -gr_fun(t, z, X), method = "L-BFGS-B",
                   lower = c(rep(-Inf, k), L), control = list(maxit = 3000, factr = 10)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  c(lam = best$par[k + 1], ll = -best$value)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(101)
cells <- rbind(expand.grid(p = 1, rho = 0, lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)),
               expand.grid(p = c(5, 10), rho = c(0, 0.5, 0.8), lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)))
B <- 500; alpha <- -1
OUT <- vector("list", nrow(cells)); t0 <- Sys.time()
for (k in seq_len(nrow(cells))) {
  if (k == 14) set.seed(101 + 14)
  cl <- cells[k, ]; D <- make_design(cl$n, cl$p, cl$rho); X <- D$X
  delta <- true_delta(cl$p, D$kc); th0 <- c(alpha, delta, cl$lambda); K <- length(th0)
  res <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(alpha, delta))) * rtpn(cl$n, cl$lambda)
    f <- fit_ll(z, X); e <- exp_fit(z, X)
    lh <- f$par[K]
    se <- tryCatch(sqrt(diag(info_inv(X, lh))), error = function(err) rep(NA, K))
    bx <- c(NA, NA, NA, NA)
    if (lh < -5 || f$logLik <= e$logLik + 1e-3) bx <- c(fit_box(z, X, -20), fit_box(z, X, -60))
    c(f$par, se, f$logLik, e$logLik, e$R, bx)
  }, error = function(err) rep(NA_real_, 2 * K + 7)), mc.cores = NC)
  res <- lapply(res, function(r) if (is.numeric(r) && length(r) == 2 * K + 7) r else rep(NA_real_, 2 * K + 7))
  M <- do.call(rbind, res)
  colnames(M) <- c(paste0("est", 1:K), paste0("se", 1:K), "ll", "llE", "R", "b20_lam", "b20_ll", "b60_lam", "b60_ll")
  OUT[[k]] <- list(cell = cl, th0 = th0, X = X, M = M)
  cat(sprintf("[%2d/84] %s  %.1f min\n", k, paste(unlist(cl), collapse = " "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
saveRDS(OUT, "results/simA_reps.rds")

## ---------- summaries under both criteria ----------
summ <- function(o, crit) {
  M <- o$M; th0 <- o$th0; K <- length(th0); X <- o$X; cl <- o$cell
  failed <- is.na(M[, "ll"]); nfail <- sum(failed); M <- M[!failed, , drop = FALSE]
  lh <- M[, K]
  nonex <- if (crit == "old") lh < -20 else !(M[, "ll"] > M[, "llE"] + 1e-6)
  ok <- !nonex
  E <- sweep(M[ok, 1:K, drop = FALSE], 2, th0); S <- M[ok, K + 1:K, drop = FALSE]
  covr <- colMeans(abs(E) <= 1.96 * S)
  js <- 2:(K - 1); jl <- K
  data.frame(cl, failed = nfail, nonexist_n = sum(nonex), nonexist = mean(nonex),
    slope_absbias = mean(abs(colMeans(E[, js, drop = FALSE]))),
    slope_rmse = mean(sqrt(colMeans(E[, js, drop = FALSE]^2))),
    slope_rmse_asym = mean(sqrt(diag(info_inv(X, cl$lambda))[js])),
    slope_cov = mean(covr[js]),
    lam_bias = mean(E[, jl]), lam_medbias = median(E[, jl]),
    lam_rmse = sqrt(mean(E[, jl]^2)), lam_cov = covr[jl])
}
old <- do.call(rbind, lapply(OUT, summ, crit = "old"))
new <- do.call(rbind, lapply(OUT, summ, crit = "lik"))
write.csv(old, "results/simA_oldcrit_repro.csv", row.names = FALSE)
write.csv(new, "results/simA_likcrit.csv", row.names = FALSE)
## reproduction check against the original summaries
orig <- read.csv("results/simA.csv")
cols <- c("slope_rmse", "lam_bias", "lam_rmse", "lam_cov")
cat("max abs difference (reproduction, old criterion) per column:\n")
print(sapply(cols, function(cc) max(abs(orig[[cc]] - old[[cc]]), na.rm = TRUE)))
cat("failed: orig", sum(orig$failed), " repro", sum(old$failed), "\n")
## classification details
det <- do.call(rbind, lapply(OUT, function(o) {
  M <- o$M; K <- length(o$th0); M <- M[!is.na(M[, "ll"]), , drop = FALSE]
  lik <- !(M[, "ll"] > M[, "llE"] + 1e-6); oldc <- M[, K] < -20; thm <- M[, "R"] >= 2
  b20 <- ifelse(is.na(M[, "b20_ll"]), FALSE, !(M[, "b20_ll"] > M[, "llE"] + 1e-6))
  b60 <- ifelse(is.na(M[, "b60_ll"]), FALSE, !(M[, "b60_ll"] > M[, "llE"] + 1e-6))
  data.frame(o$cell, n_lik = sum(lik), n_old = sum(oldc), n_R = sum(thm),
             lik_vs_old = sum(lik != oldc), lik_vs_R = sum(lik != thm),
             lik_vs_b20 = sum(lik != b20), lik_vs_b60 = sum(lik != b60),
             min_lam_exist = min(M[!lik, K]), max_lam_nonexist = if (any(lik)) max(M[lik, K]) else NA)
}))
write.csv(det, "results/simA_classification.csv", row.names = FALSE)
print(colSums(det[, c("n_lik", "n_old", "n_R", "lik_vs_old", "lik_vs_R", "lik_vs_b20", "lik_vs_b60")]))
print(det[det$lik_vs_old > 0 | det$lik_vs_R > 0 | det$lik_vs_b20 > 0 | det$lik_vs_b60 > 0, ])
cat("total time", as.numeric(difftime(Sys.time(), t0, units = "mins")), "min\n")
