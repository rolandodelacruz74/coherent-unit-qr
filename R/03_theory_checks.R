# =====================================================================
# Verificaciones numericas de resultados teoricos candidatos
#  (T1) Invariancia en tau bajo enlace log-log
#  (T2) Existencia del MLE (caso iid): finito sii 1 < m2/m1^2 < 2
#  (T3) Patologia de la simulacion con lambda = -1 explicada por (T2)
# =====================================================================
source("R/models.R"); options(warn = -1); set.seed(1)
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS
X <- cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))

## ---- T1: enlace log-log => mismo modelo para todo tau --------------
cat("== T1: UTPN con enlace log-log, ajustes separados ==\n")
T1 <- t(sapply(c(0.1, 0.25, 0.5, 0.75, 0.9), function(t) {
  f <- fit_qr(y, X, t, "UTPN", link = "loglog", hessian = FALSE); c(tau = t, f$par, logLik = f$logLik)
}))
print(round(T1, 4))
fL <- fit_qr(y, X, 0.5, "UTPN", link = "loglog"); fp <- fitted_parts(fL, X)
rq_res <- qnorm(putpn(y, fp$mu, fp$lam, 0.5))
cat("Shapiro-Wilk residuos cuantilicos (log-log):", signif(shapiro.test(rq_res)$p.value, 3), "\n")
cat("Comparacion de enlaces en otros modelos (tau = 0.5), logLik:\n")
print(round(sapply(c("UW", "UGHN", "KUMAR"), function(m)
  sapply(c("logit", "loglog"), function(l) fit_qr(y, X, 0.5, m, link = l, hessian = FALSE)$logLik)), 2))

## ---- T2: existencia del MLE en el caso iid --------------------------
## Z = -log Y ~ TPN(sigma, lambda). E Z^2 / (E Z)^2 = g(lambda) en (1, 2)
g <- function(l) { h <- exp(dnorm(l, log = TRUE) - pnorm(l, log.p = TRUE))
                   (1 + l^2 + l * h) / (l + h)^2 }
cat("\n== T2: g(lambda) = E Z^2/(E Z)^2 ==\n")
print(round(sapply(c(-20, -5, -2, -1, 0, 0.75, 1, 3, 6, 20), g), 4))

mle_iid <- function(z) {          # z = -log y ; perfil en lambda (ec. del paper)
  nll <- function(th) { s <- exp(th[1]); l <- th[2]
    -sum(-pnorm(l, log.p = TRUE) - log(s) + dnorm(z / s - l, log = TRUE)) }
  o <- optim(c(log(mean(z)), 0), nll, method = "L-BFGS-B",
             lower = c(-20, -60), upper = c(20, 60)); o$par[2]
}
cat("\n   lambda  n  P(m2/m1^2 >= 2)  P(lambda_hat en cota -60)  acuerdo\n")
for (l in c(-1, 0.75, 3)) for (n in c(10, 20, 50, 100)) {
  sim <- replicate(1000, { z <- qnorm(runif(n) * (1 - pnorm(-l)) + pnorm(-l)) + l  # TPN(1,l)
                           c(R = mean(z^2) / mean(z)^2, lh = mle_iid(z)) })
  nonex <- sim["R", ] >= 2; atb <- sim["lh", ] < -55
  cat(sprintf("%8.2f %3d %10.3f %20.3f %12.3f\n", l, n, mean(nonex), mean(atb), mean(nonex == atb)))
}

## ---- T3: regresion, lambda = -1 (escenario de la Tabla 1) ----------
cat("\n== T3: regresion lambda=-1, tau=0.5, beta=(1,2), 300 replicas ==\n")
for (n in c(20, 50, 100)) {
  x <- rnorm(n); Xs <- cbind(1, x); mu <- plogis(1 + 2 * x)
  res <- replicate(300, {
    ys <- pmin(pmax(rutpn(n, mu, -1, 0.5), 1e-12), 1 - 1e-12)
    f <- fit_qr(ys, Xs, 0.5, "UTPN", hessian = FALSE)
    r <- log(ys) / log(mu)                       # r_i = Z_i / (-log mu_i) ~ iid TPN
    c(lh = unname(f$par[3]), R = mean(r^2) / mean(r)^2)
  })
  big <- res["lh", ] < -5
  cat(sprintf("n=%3d  P(lambda_hat < -5)=%.3f  mediana sesgo=%.3f  media sesgo=%.2f  P(R>=2 | lambda_hat<-5)=%.2f  P(R>=2 | resto)=%.2f\n",
              n, mean(big), median(res["lh", ]) + 1, mean(res["lh", ]) + 1,
              mean(res["R", big] >= 2), mean(res["R", !big] >= 2)))
}
