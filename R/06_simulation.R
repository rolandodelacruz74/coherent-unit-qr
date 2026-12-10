# =====================================================================
# Estudio de simulacion del paper 1
#  Estudio A: modelo bien especificado (UTPN log-log). Factores: p, rho,
#             lambda, n. Sesgo, sesgo mediano, RMSE, cobertura Wald 95%
#             (informacion esperada), no existencia del MLE y concordancia
#             con el criterio del Teorema 3.
#  Estudio B: estimacion de cuantiles condicionales bajo especificacion
#             correcta y mala especificacion; comparacion de metodos.
# Uso: Rscript R/06_simulation.R A   |   Rscript R/06_simulation.R B
# =====================================================================
suppressMessages({library(parallel); library(quantreg)})
options(warn = -1)
source("R/sim_functions.R"); source("R/models.R")
dir.create("results", showWarnings = FALSE)
args <- commandArgs(TRUE); study <- if (length(args)) args[1] else "A"
NC <- 2

if (study == "A") {
  RNGkind("L'Ecuyer-CMRG"); set.seed(101)
  cells <- rbind(expand.grid(p = 1, rho = 0, lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)),
                 expand.grid(p = c(5, 10), rho = c(0, 0.5, 0.8), lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)))
  B <- 500; alpha <- -1
  out <- vector("list", nrow(cells)); k0 <- 1
  if (file.exists("results/simA.rds")) { prev <- readRDS("results/simA.rds")
    for (j in seq_len(nrow(prev))) out[[j]] <- prev[j, ]; k0 <- nrow(prev) + 1; set.seed(101 + k0) }
  for (k in k0:nrow(cells)) {
    cl <- cells[k, ]; D <- make_design(cl$n, cl$p, cl$rho); X <- D$X
    delta <- true_delta(cl$p, D$kc); th0 <- c(alpha, delta, cl$lambda)
    K <- length(th0)
    res <- mclapply(1:B, function(b) tryCatch({
      z <- exp(drop(X %*% c(alpha, delta))) * rtpn(cl$n, cl$lambda)
      f <- fit_ll(z, X); RE <- R_exp(z, X)
      div <- f$par[length(f$par)] < -20
      se <- if (!div) sqrt(diag(info_inv(X, f$par[length(f$par)]))) else rep(NA, length(th0))
      c(f$par, se, div, RE)
    }, error = function(e) rep(NA_real_, 2 * K + 2)), mc.cores = NC)
    res <- lapply(res, function(r) if (is.numeric(r) && length(r) == 2 * K + 2) r else rep(NA_real_, 2 * K + 2))
    M <- do.call(rbind, res); failed <- is.na(M[, 2 * K + 1]); nfail <- sum(failed); M <- M[!failed, , drop = FALSE]
    est <- M[, 1:K, drop = FALSE]; se <- M[, K + 1:K, drop = FALSE]
    div <- M[, 2 * K + 1] == 1; RE <- M[, 2 * K + 2]
    ok <- !div
    E <- sweep(est[ok, , drop = FALSE], 2, th0); S <- se[ok, , drop = FALSE]
    covr <- colMeans(abs(E) <= 1.96 * S)
    js <- 2:(K - 1); jl <- K
    out[[k]] <- data.frame(cl, reps = B, failed = nfail, nonexist = mean(div), RE_ge2 = mean(RE >= 2),
      agree_thm3 = mean(div == (RE >= 2)),
      slope_absbias = mean(abs(colMeans(E[, js, drop = FALSE]))),
      slope_rmse = mean(sqrt(colMeans(E[, js, drop = FALSE]^2))),
      slope_rmse_asym = mean(sqrt(diag(info_inv(X, cl$lambda))[js])),
      slope_cov = mean(covr[js]), slope_cov_min = min(covr[js]),
      int_bias = mean(E[, 1]), int_cov = covr[1],
      lam_bias = mean(E[, jl]), lam_medbias = median(E[, jl]),
      lam_rmse = sqrt(mean(E[, jl]^2)), lam_cov = covr[jl])
    cat(sprintf("[A %2d/%d] p=%2d rho=%.1f lambda=%5.2f n=%3d  noexist=%.3f agree=%.3f slope_cov=%.3f lam_cov=%.3f\n",
                k, nrow(cells), cl$p, cl$rho, cl$lambda, cl$n, mean(div), mean(div == (RE >= 2)),
                mean(covr[js]), covr[jl]))
    saveRDS(do.call(rbind, out[1:k]), "results/simA.rds")
  }
  A <- do.call(rbind, out); write.csv(A, "results/simA.csv", row.names = FALSE)
}

if (study == "B") {
  RNGkind("L'Ecuyer-CMRG"); set.seed(202)
  PS <- c(0.1, 0.5, 0.9); B <- 300
  dgps <- c("UTPN-LL", "UTPN-logit", "Kumaraswamy", "Beta", "UTPN-LL contam.")
  gen <- function(dgp, x, b) {
    n <- length(x)
    if (dgp %in% c("UTPN-LL", "UTPN-LL contam.")) {
      sig <- exp(-1 + 0.4 * x - 0.3 * b)
      Q <- sapply(PS, function(p) exp(-sig * cfun(p, 0.75)))
      y <- exp(-sig * rtpn(n, 0.75))
      if (dgp == "UTPN-LL contam.") { j <- sample(n, round(0.05 * n)); y[j] <- runif(length(j), 0.001, 0.02) }
    } else if (dgp == "UTPN-logit") {
      mu <- plogis(0.3 + 0.8 * x - 0.5 * b)
      Q <- sapply(PS, function(p) qutpn(p, mu, 0.75, 0.5)); y <- rutpn(n, mu, 0.75, 0.5)
    } else if (dgp == "Kumaraswamy") {
      mu <- plogis(0.3 + 0.8 * x - 0.5 * b)
      Q <- sapply(PS, function(p) qkum(p, mu, 3, 0.5)); y <- qkum(runif(n), mu, 3, 0.5)
    } else {
      mu <- plogis(0.3 + 0.6 * x - 0.4 * b); phi <- 10
      Q <- sapply(PS, function(p) qbeta(p, mu * phi, (1 - mu) * phi)); y <- rbeta(n, mu * phi, (1 - mu) * phi)
    }
    list(y = pmin(pmax(y, 1e-10), 1 - 1e-10), Q = Q)
  }
  out <- list()
  for (dgp in dgps) for (n in c(100, 300)) {
    res <- mclapply(1:B, function(r) {
      x <- rnorm(n); b <- rbinom(n, 1, 0.5); X <- cbind(1, x, b)
      g <- gen(dgp, x, b); y <- g$y; z <- -log(y)
      fl <- fit_ll(z, X)
      Qh <- list(
        "UTPN-LL (single)" = sapply(PS, function(p) exp(-exp(drop(X %*% fl$par[1:3])) * cfun(p, fl$par[4]))),
        "UTPN-logit (separate)" = sapply(PS, function(p) predict_q(fit_qr(y, X, p, "UTPN", hessian = FALSE), X, p)),
        "Kumaraswamy (separate)" = sapply(PS, function(p) predict_q(fit_qr(y, X, p, "KUMAR", hessian = FALSE), X, p)),
        "Linear QR, logit(y)" = sapply(PS, function(p) plogis(drop(X %*% coef(rq(qlogis(y) ~ X - 1, tau = p))))),
        "Linear QR, loglog(y)" = sapply(PS, function(p) exp(-exp(-drop(X %*% coef(rq(-log(z) ~ X - 1, tau = p)))))))
      do.call(rbind, lapply(names(Qh), function(m) data.frame(method = m, p = PS,
        rmse = sqrt(colMeans((Qh[[m]] - g$Q)^2)))))
    }, mc.cores = NC)
    R <- do.call(rbind, res)
    ag <- aggregate(rmse ~ method + p, R, mean); ag$dgp <- dgp; ag$n <- n
    out[[length(out) + 1]] <- ag
    cat(sprintf("[B] %s n=%d listo\n", dgp, n))
    saveRDS(do.call(rbind, out), "results/simB.rds")
  }
  Bres <- do.call(rbind, out); write.csv(Bres, "results/simB.csv", row.names = FALSE)
}
