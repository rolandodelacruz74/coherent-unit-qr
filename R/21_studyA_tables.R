# Study A tables: likelihood criterion alone (results/simA_likcrit.csv, comparison with simA.csv), then the
# hierarchical classification used in the paper (results/simA_final.csv)
A <- read.csv("results/simA_likcrit.csv"); O <- read.csv("results/simA.csv")
f2 <- function(x) ifelse(x < 0, sprintf("$%.2f$", x), sprintf("%.2f", x))
f2 <- function(x) { s <- sprintf("%.2f", x); ifelse(substr(s,1,1)=="-", paste0("$", s, "$"), s) }
row <- function(r, first) sprintf("%s & %d & %d & %.3f & %.3f (%.3f) & %.2f & %s & %s & %.2f & %.2f \\\\",
  if (first) { if (r$lambda == -1) "$-1$" else if (r$lambda == 0.75) "$0.75$" else "$3$" } else "",
  r$p, r$n, r$slope_absbias, r$slope_rmse, r$slope_rmse_asym, r$slope_cov, f2(r$lam_bias), f2(r$lam_medbias), r$lam_rmse, r$lam_cov)
for (rh in c(0, 0.8)) { cat("\n% rho =", rh, "\n")
  S <- A[A$rho == rh & A$n %in% c(50, 200, 500), ]; S <- S[order(S$lambda, S$p, S$n), ]
  if (rh == 0.8) S <- S[S$p > 1, ]
  last <- NA; for (i in seq_len(nrow(S))) { r <- S[i, ]; cat(row(r, !identical(last, r$lambda)), "\n"); last <- r$lambda } }
d <- cbind(A[, 1:4], fail_old = O$failed, non_old = round(O$nonexist * 500), non_new = A$nonexist_n,
  dl_bias = A$lam_bias - O$lam_bias, dl_rmse = A$lam_rmse - O$lam_rmse, dl_cov = A$lam_cov - O$lam_cov,
  ds_rmse = A$slope_rmse - O$slope_rmse, ds_cov = A$slope_cov - O$slope_cov, ds_bias = A$slope_absbias - O$slope_absbias)
print(d[apply(abs(d[, 8:13]), 1, max) > 1e-9, ], digits = 3)
cat("max nonexist:", max(A$nonexist), "at", unlist(A[which.max(A$nonexist), 1:4]), "\n")
cat("nonexist for lambda>0:", sum(A$nonexist_n[A$lambda > 0]), "\n")
cat("max slope absbias excl. worst:", sort(A$slope_absbias, decreasing = TRUE)[1:3], "\n")
r <- A$slope_rmse / A$slope_rmse_asym; cat("rmse ratio n>=100:", max(r[A$n >= 100]), " n=50:", max(r[A$n == 50]), "\n")
cat("slope cov p=10 n=50:", range(A$slope_cov[A$p == 10 & A$n == 50]), "; min n>=200:", min(A$slope_cov[A$n >= 200]), "\n")
print(A[A$lambda==-1 & A$p==10 & A$n==50, c("rho","lam_cov","slope_absbias","slope_rmse","slope_rmse_asym","slope_cov")])
## ---------- hierarchical existence classification (32_hier_existence.R) ----------
## (i) R(delta_E) < 2: the estimator exists (Theorem thm:exist-reg(iii)); where the optimizer had not
##     found a point above ell_E(delta_E) + 1e-6, or stopped at lambda-hat < -50, the estimate is the
##     interior maximizer of the profile log-likelihood (results/simA_refit.csv); all Wald standard
##     errors are recomputed with info_inv (stable evaluation of the inverse expected information);
## (ii) otherwise, likelihood comparison (optimizer output, or profile on a grid: results/hier_existence_A.csv);
## (iii) otherwise, nonexistence indicated numerically; such replicates are excluded.
## (iv) every estimate of an existing estimator (BFGS output, or the profile refit of (i)) is polished by Newton's
##     method with the analytic observed information / root of the profile score until max|score| < 1e-10,
##     accepted only if the log-likelihood does not decrease (33_polish_estimates.R, results/simA_polished.rds).
source("R/sim_functions.R")
O <- readRDS("results/simA_reps.rds"); RF <- read.csv("results/simA_refit.csv"); HA <- read.csv("results/hier_existence_A.csv")
PA <- readRDS("results/simA_polished.rds")
summ_h <- function(k) { o <- O[[k]]; M <- o$M; th0 <- o$th0; K <- length(th0); X <- o$X; cl <- o$cell
  est <- M[, 1:K, drop = FALSE]; se <- M[, K + 1:K, drop = FALSE]
  for (r in which(RF$cell == k)) { i <- RF$rep[r]
    est[i, ] <- as.numeric(strsplit(RF$est[r], ";")[[1]]); se[i, ] <- as.numeric(strsplit(RF$se[r], ";")[[1]]) }
  cert_grid <- seq_len(nrow(M)) %in% HA$rep[HA$cell == k & HA$class == "lik"]
  ex <- M[, "R"] < 2 | M[, "ll"] > M[, "llE"] + 1e-6 | cert_grid
  stopifnot(identical(which(ex), as.integer(PA[[k]]$rep)), all(PA[[k]]$maxg < 1e-10), all(PA[[k]]$acc == 1))
  est[PA[[k]]$rep, ] <- PA[[k]]$est
  ## Wald standard errors from the inverse expected information at the estimate, evaluated stably
  ## (info_inv, sim_functions.R); replaces the stored values, computed with the direct formulas
  for (i in which(ex)) se[i, ] <- sqrt(diag(info_inv(X, est[i, K])))
  E <- sweep(est[ex, , drop = FALSE], 2, th0); S <- se[ex, , drop = FALSE]
  cv <- abs(E) <= 1.96 * S; cv[is.na(cv)] <- FALSE; covr <- colMeans(cv)
  js <- 2:(K - 1); jl <- K
  data.frame(cl, failed = 0, nonexist_n = sum(!ex), nonexist = mean(!ex),
    n_thm = sum(M[, "R"] < 2), n_refit = sum(RF$cell == k),
    slope_absbias = mean(abs(colMeans(E[, js, drop = FALSE]))),
    slope_rmse = mean(sqrt(colMeans(E[, js, drop = FALSE]^2))),
    slope_rmse_asym = mean(sqrt(diag(info_inv(X, cl$lambda))[js])),
    slope_cov = mean(covr[js]),
    lam_bias = mean(E[, jl]), lam_medbias = median(E[, jl]),
    lam_rmse = sqrt(mean(E[, jl]^2)), lam_cov = covr[jl]) }
F <- do.call(rbind, lapply(seq_along(O), summ_h))
write.csv(F, "results/simA_final.csv", row.names = FALSE)
cat("hierarchical: nonexistent (indicated numerically)", sum(F$nonexist_n), "; max", max(F$nonexist), "at",
    unlist(F[which.max(F$nonexist), 1:4]), "; lambda>0:", sum(F$nonexist_n[F$lambda > 0]), "\n")
old <- read.csv("results/simA_likcrit.csv")
cc <- c("nonexist_n", "slope_absbias", "slope_rmse", "slope_cov", "lam_bias", "lam_medbias", "lam_rmse", "lam_cov")
dd <- abs(as.matrix(F[, cc]) - as.matrix(old[, cc])); ch <- rowSums(dd) > 1e-9
cat("cells that differ from the likelihood criterion alone:\n"); print(cbind(F[ch, 1:4], round(F[ch, cc], 3)))
cat("max slope absbias:", sort(F$slope_absbias, decreasing = TRUE)[1:3], "\n")
r <- F$slope_rmse / F$slope_rmse_asym; cat("rmse ratio n>=100:", max(r[F$n >= 100]), " n=50:", max(r[F$n == 50]), "\n")
cat("slope cov p=10 n=50:", range(F$slope_cov[F$p == 10 & F$n == 50]), "; min n>=200:", min(F$slope_cov[F$n >= 200]), "\n")
for (rh in c(0, 0.8)) { cat("\n% rho =", rh, "(hierarchical)\n")
  S <- F[F$rho == rh & F$n %in% c(50, 200, 500), ]; S <- S[order(S$lambda, S$p, S$n), ]
  if (rh == 0.8) S <- S[S$p > 1, ]
  last <- NA; for (i in seq_len(nrow(S))) { r <- S[i, ]; cat(row(r, !identical(last, r$lambda)), "\n"); last <- r$lambda } }
## contribution of the refitted data sets to the mean squared error of lambda-hat
for (r in seq_len(nrow(RF))) { k <- RF$cell[r]; f <- F[k, ]; lr <- PA[[k]]$est[PA[[k]]$rep == RF$rep[r], ncol(PA[[k]]$est)]
  cat(sprintf("cell %d (p=%d, rho=%g, lambda=%g, n=%d): refit lambda %.2f, contribution to MSE %.2f of %.2f\n", k, f$p, f$rho, f$lambda, f$n,
      lr, (lr - f$lambda)^2 / (500 - f$nonexist_n), f$lam_rmse^2)) }
