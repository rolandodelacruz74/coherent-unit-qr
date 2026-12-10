# =====================================================================
# Study C, additional scenario (paper 1): quantile-varying effects on the
# log-log scale.  Z = -log Y,
#     log Z_i = -1 + 0.4 x_i - 0.3 b_i + exp(c x_i) eps_i,  eps_i = log W_i,
#     W_i ~ TPN(1, 0.75),
# so Z_i = sigma_i W_i^{s_i}, s_i = exp(c x_i). For c = 0 this is model (1)
# of Study C (UTPN log-log, lambda = 0.75); for c != 0 the error family is
# a power transformation of TPN and the slopes of x on the log-log scale
# depend on tau:  d loglog Q_tau(x) / dx = -0.4 - c exp(c x) log c_lambda(tau).
# Methods and metric as in Study C (06_simulation.R, study "B").
# Usage (from the repository root): Rscript R/19_studyC_het.R
# =====================================================================
suppressMessages({library(parallel); library(quantreg)})
options(warn = -1)
source("R/sim_functions.R"); source("R/models.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(919)
PS <- c(0.1, 0.5, 0.9); B <- as.integer(Sys.getenv("BREPS", "300")); NC <- 2; LAM <- 0.75
CS <- c(0, 0.1, 0.2)
## true local log-log slopes of x at x = 0
slopes <- t(sapply(CS, function(cc) -0.4 - cc * log(cfun(PS, LAM))))
dimnames(slopes) <- list(paste0("c=", CS), paste0("tau=", PS)); print(round(slopes, 3))
gen <- function(cc, x, b) {
  n <- length(x); sig <- exp(-1 + 0.4 * x - 0.3 * b); s <- exp(cc * x)
  Q <- sapply(PS, function(p) exp(-sig * cfun(p, LAM)^s))
  y <- exp(-sig * rtpn(n, LAM)^s)
  list(y = pmin(pmax(y, 1e-10), 1 - 1e-10), Q = Q)
}
out <- list(); t0 <- Sys.time()
for (cc in CS) for (n in c(100, 300)) {
  res <- mclapply(1:B, function(r) {
    x <- rnorm(n); b <- rbinom(n, 1, 0.5); X <- cbind(1, x, b)
    g <- gen(cc, x, b); y <- g$y; z <- -log(y)
    fl <- fit_ll(z, X); e <- exp_fit(z, X)
    Qh <- list(
      "UTPN-LL (single)" = sapply(PS, function(p) exp(-exp(drop(X %*% fl$par[1:3])) * cfun(p, fl$par[4]))),
      "UTPN-logit (separate)" = sapply(PS, function(p) predict_q(fit_qr(y, X, p, "UTPN", hessian = FALSE), X, p)),
      "Kumaraswamy (separate)" = sapply(PS, function(p) predict_q(fit_qr(y, X, p, "KUMAR", hessian = FALSE), X, p)),
      "Linear QR, logit(y)" = sapply(PS, function(p) plogis(drop(X %*% coef(rq(qlogis(y) ~ X - 1, tau = p))))),
      "Linear QR, loglog(y)" = sapply(PS, function(p) exp(-exp(-drop(X %*% coef(rq(-log(z) ~ X - 1, tau = p)))))))
    rbind(do.call(rbind, lapply(names(Qh), function(m) data.frame(method = m, p = PS,
            rmse = sqrt(colMeans((Qh[[m]] - g$Q)^2))))),
          data.frame(method = c("exists", "lambda_hat"), p = NA,
                     rmse = c(fl$logLik > e$logLik + 1e-6, fl$par[4])))
  }, mc.cores = NC)
  R <- do.call(rbind, res)
  aux <- R[is.na(R$p), ]; R <- R[!is.na(R$p), ]
  ag <- aggregate(rmse ~ method + p, R, mean); ag$c <- cc; ag$n <- n
  ag$nonexist <- sum(aux$rmse[aux$method == "exists"] == 0)
  ag$lambda_med <- median(aux$rmse[aux$method == "lambda_hat"])
  out[[length(out) + 1]] <- ag
  cat(sprintf("c=%.1f n=%d done, %.1f min\n", cc, n, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(do.call(rbind, out), Sys.getenv("OUTF", "results/simC_het.rds"))
}
H <- do.call(rbind, out)
write.csv(H, sub("rds$", "csv", Sys.getenv("OUTF", "results/simC_het.rds")), row.names = FALSE)
W <- reshape(H[, c("method", "p", "c", "n", "rmse")], idvar = c("c", "n", "p"), timevar = "method", direction = "wide")
W <- W[order(W$c, W$n, W$p), ]; names(W) <- sub("rmse.", "", names(W))
W[, -(1:3)] <- round(100 * W[, -(1:3)], 2); print(W, row.names = FALSE)
print(unique(H[, c("c", "n", "nonexist", "lambda_med")]))
cat("total time", as.numeric(difftime(Sys.time(), t0, units = "mins")), "min\n")
