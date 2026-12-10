# =====================================================================
# Calculos complementarios del paper 1
#  (M1) Tabla de log-verosimilitud por modelo y enlace (bodyfat, tau0 = 0.5)
#  (M2) Probabilidad de no existencia del MLE (caso iid): Monte Carlo vs
#       aproximacion delta P(R_n >= 2) ~ 1 - Phi(sqrt(n) (2 - r) / nu)
#  (M3) Inspeccion de replicas discordantes con el criterio del Teorema 3
# =====================================================================
suppressMessages({library(parallel)}); options(warn = -1)
source("R/models.R"); source("R/sim_functions.R")

## ---- M1 ----
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS
X <- cbind(1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))
M1 <- sapply(c("logit", "probit", "cloglog", "loglog"), function(lk)
  sapply(c("UTPN", "UW", "UGHN", "KUMAR"), function(m) fit_qr(y, X, 0.5, m, lk, hessian = FALSE)$logLik))
cat("== M1: logLik por modelo (filas) y enlace (columnas) ==\n"); print(round(M1, 2))
write.csv(round(M1, 2), "results/links_all_models.csv")

## ---- M2 ----
mom_k <- function(k, l) integrate(function(z) z^k * dnorm(z - l) / pnorm(l), 0, Inf, rel.tol = 1e-12)$value
nu_fun <- function(l) {
  m <- sapply(1:4, mom_k, l = l); t1 <- m[1]; t2 <- m[2]
  S <- matrix(c(m[2] - m[1]^2, m[3] - m[1] * m[2], m[3] - m[1] * m[2], m[4] - m[2]^2), 2)
  g <- c(-2 * t2 / t1^3, 1 / t1^2); list(r = t2 / t1^2, nu = sqrt(drop(t(g) %*% S %*% g)))
}
set.seed(2026); B <- 20000; M2 <- NULL
for (l in c(-1, 0.75)) { nf <- nu_fun(l)
  for (n in c(10, 20, 50, 100)) {
    R <- replicate(B, { z <- rtpn(n, l); mean(z^2) / mean(z)^2 })
    M2 <- rbind(M2, data.frame(lambda = l, n = n, MC = mean(R >= 2),
                               delta = 1 - pnorm(sqrt(n) * (2 - nf$r) / nf$nu)))
  } }
cat("\n== M2: P(no existencia), Monte Carlo (20000) vs aproximacion delta ==\n"); print(M2, digits = 3)
write.csv(M2, "results/nonexistence_delta.csv", row.names = FALSE)

## ---- M3 ----
## Para cada replica: ajuste sin restriccion; si lambda_hat < -20 se declara divergente.
## Discordancia tipo A: R_E >= 2 pero ajuste finito  -> comparar logLik con la frontera:
##   si l(ajuste) > l_E + 1e-6 seria contraejemplo de la Conjetura 1.
## Discordancia tipo B: R_E < 2 pero ajuste divergente -> el Teorema 3 garantiza un
##   MLE finito: se reajusta con mas inicios para confirmarlo.
RNGkind("L'Ecuyer-CMRG"); set.seed(7)
cells <- expand.grid(p = c(1, 5, 10), n = c(50, 100), lambda = -1)
M3 <- NULL
for (k in seq_len(nrow(cells))) {
  cl <- cells[k, ]; D <- make_design(cl$n, cl$p, 0); Xd <- D$X; del <- true_delta(cl$p, D$kc)
  out <- mclapply(1:2000, function(b) tryCatch({
    z <- exp(drop(Xd %*% c(-1, del))) * rtpn(cl$n, cl$lambda)
    f <- fit_ll(z, Xd); RE <- R_exp(z, Xd); lh <- f$par[length(f$par)]
    ge <- glm.fit(Xd, z, family = Gamma(link = "log")); llE <- sum(dexp(z, 1 / ge$fitted.values, log = TRUE))
    type <- if (RE >= 2 && lh >= -20) "A" else if (RE < 2 && lh < -20) "B" else "ok"
    extra <- NA
    if (type == "B") { f2 <- fit_ll(z, Xd, starts = c(-10, -5, -3, -1, 0, 1, 3)); extra <- f2$par[length(f2$par)] }
    c(type = type, RE = RE, lh = lh, gap = f$logLik - llE, refit = extra)
  }, error = function(e) c(type = "err", RE = NA, lh = NA, gap = NA, refit = NA)), mc.cores = 2)
  O <- as.data.frame(do.call(rbind, out)); for (v in c("RE", "lh", "gap", "refit")) O[[v]] <- as.numeric(O[[v]])
  M3 <- rbind(M3, data.frame(cl, n_A = sum(O$type == "A"), n_B = sum(O$type == "B"), n_err = sum(O$type == "err"),
                             max_gap_A = if (any(O$type == "A")) max(O$gap[O$type == "A"]) else NA,
                             lh_A = if (any(O$type == "A")) paste(round(O$lh[O$type == "A"], 1), collapse = ";") else "",
                             refit_B = if (any(O$type == "B")) paste(round(O$refit[O$type == "B"], 2), collapse = ";") else ""))
  print(tail(M3, 1))
}
write.csv(M3, "results/discordant_inspection.csv", row.names = FALSE)
