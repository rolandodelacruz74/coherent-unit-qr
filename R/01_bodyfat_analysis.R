# =====================================================================
# Analisis de bodyfat (ARMS): reproduccion, coherencia entre cuantiles,
# validacion cruzada con perdida pinball, residuos, enlaces, lambda ~ z,
# curvas de centiles con bandas por metodo delta.
# Uso: Rscript R/01_bodyfat_analysis.R  (desde la carpeta del proyecto)
# =====================================================================
suppressMessages({library(quantreg); library(numDeriv)})
source("R/models.R")
dir.create("results", showWarnings = FALSE)
set.seed(20261030)
options(warn = -1)

load("data/bodyfat.rda")
d <- bodyfat
y <- d$ARMS
make_X <- function(d) cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI,
                            MALE = as.numeric(d$SEX == 2),
                            IPAQ1 = as.numeric(d$IPAQ == 1),
                            IPAQ2 = as.numeric(d$IPAQ == 2))
X <- make_X(d)
TAUS <- c(0.10, 0.25, 0.50, 0.75, 0.90)
MODS <- names(MODELS)

## ---------------------------------------------------------------------
## 1. Ajustes separados por tau (reproduce Tablas 7 y 8) con CAIC correcto
## ---------------------------------------------------------------------
fits <- list()
for (m in MODS) for (t in TAUS) fits[[paste(m, t)]] <- fit_qr(y, X, t, m)
tab_ic <- do.call(rbind, lapply(names(fits), function(k) {
  f <- fits[[k]]
  data.frame(model = f$model, tau = f$tau, lambda = unname(MODELS[[f$model]]$lam_tr(f$par[f$p + 1])),
             t(round(ic_table(f), 2)))
}))
write.csv(tab_ic, "results/tab_ic_separate_fits.csv", row.names = FALSE)
cat("\n== 1. Ajustes separados: criterios de informacion ==\n"); print(tab_ic, row.names = FALSE)

## ---------------------------------------------------------------------
## 2. Verosimilitud perfil en tau0: tau cambia el modelo
## ---------------------------------------------------------------------
tau_grid <- c(0.02, seq(0.05, 0.95, by = 0.05), 0.98)
prof <- do.call(rbind, lapply(MODS, function(m) {
  data.frame(model = m, tau0 = tau_grid,
             logLik = sapply(tau_grid, function(t) fit_qr(y, X, t, m, hessian = FALSE)$logLik))
}))
write.csv(prof, "results/profile_tau0.csv", row.names = FALSE)
tau0_hat <- sapply(MODS, function(m) { s <- prof[prof$model == m, ]; s$tau0[which.max(s$logLik)] })
cat("\n== 2. tau0 que maximiza la verosimilitud perfil ==\n"); print(tau0_hat)
cat("Rango de logLik en tau0 por modelo:\n")
print(tapply(prof$logLik, prof$model, function(v) round(range(v), 2)))

## ---------------------------------------------------------------------
## 3. Coherencia y cruce de cuantiles entre ajustes separados
## ---------------------------------------------------------------------
cross_report <- do.call(rbind, lapply(MODS, function(m) {
  Q <- sapply(TAUS, function(t) predict_q(fits[[paste(m, t)]], X, t))
  ncross <- sum(apply(Q, 1, function(r) any(diff(r) <= 0)))
  ## discrepancia: cuantil tau' implicado por el ajuste en 0.5 vs ajuste separado en tau'
  f05 <- fits[[paste(m, 0.5)]]
  disc <- sapply(TAUS, function(t) mean(abs(predict_q(f05, X, t) - predict_q(fits[[paste(m, t)]], X, t))))
  data.frame(model = m, obs_with_crossing = ncross,
             t(setNames(round(disc, 4), paste0("MAD_q", TAUS))))
}))
cat("\n== 3. Cruces entre ajustes separados y discrepancia con el ajuste unico (tau0=0.5) ==\n")
print(cross_report, row.names = FALSE)
write.csv(cross_report, "results/crossing_coherence.csv", row.names = FALSE)

## Region de covariables (malla) donde los ajustes separados UTPN cruzan
grid <- expand.grid(AGE = seq(18, 87, 1), BMI = seq(18.5, 29.9, 0.1), SEX = 1:2, IPAQ = 0:2)
Xg <- make_X(grid)
Qg <- sapply(TAUS, function(t) predict_q(fits[[paste("UTPN", t)]], Xg, t))
cat("Proporcion de la malla de covariables con cruce (UTPN, ajustes separados):",
    round(mean(apply(Qg, 1, function(r) any(diff(r) <= 0))), 4), "\n")

## ---------------------------------------------------------------------
## 4. Enlaces alternativos (UTPN, tau0 = 0.5 y tau0 estimado)
## ---------------------------------------------------------------------
tab_link <- do.call(rbind, lapply(names(LINKS), function(lk) {
  sapply(c(0.5, tau0_hat["UTPN"]), function(t) fit_qr(y, X, t, "UTPN", link = lk, hessian = FALSE)$logLik)
}))
dimnames(tab_link) <- list(names(LINKS), c("tau0=0.5", paste0("tau0=", tau0_hat["UTPN"])))
cat("\n== 4. logLik UTPN por enlace ==\n"); print(round(tab_link, 2))
write.csv(tab_link, "results/links.csv")

## ---------------------------------------------------------------------
## 5. Regresion para lambda (forma) : lambda_i = Z gamma
## ---------------------------------------------------------------------
Zs <- list(const = matrix(1, nrow(d), 1, dimnames = list(NULL, "(Intercept)")),
           sex   = cbind("(Intercept)" = 1, MALE = X[, "MALE"]),
           sex_bmi_age = cbind("(Intercept)" = 1, MALE = X[, "MALE"],
                               BMIc = d$BMI - 25, AGEc = (d$AGE - 46) / 10))
fz <- lapply(Zs, function(Z) fit_qr(y, X, 0.5, "UTPN", Z = Z))
tab_z <- data.frame(spec = names(fz), k = sapply(fz, `[[`, "k"),
                    logLik = round(sapply(fz, `[[`, "logLik"), 2),
                    AIC = round(sapply(fz, function(f) ic_table(f)["AIC"]), 2),
                    BIC = round(sapply(fz, function(f) ic_table(f)["BIC"]), 2))
tab_z$LRT_p_vs_const <- signif(pchisq(2 * (tab_z$logLik - tab_z$logLik[1]),
                                      tab_z$k - tab_z$k[1], lower.tail = FALSE), 3)
cat("\n== 5. lambda con covariables (UTPN, tau0 = 0.5) ==\n"); print(tab_z, row.names = FALSE)
cat("Coeficientes lambda ~ sexo:\n")
print(round(cbind(est = fz$sex$par, se = sqrt(diag(fz$sex$vcov))), 4))
write.csv(tab_z, "results/lambda_regression.csv", row.names = FALSE)

## ---------------------------------------------------------------------
## 6. Residuos cuantilicos (Dunn-Smyth) de los ajustes con enlace log-log
##    (tau0 = 0.5), los que se reportan en el paper (Seccion 7.1)
## ---------------------------------------------------------------------
set.seed(606)   # seccion autocontenida: puede ejecutarse sola tras las lineas 1-22
env_sim <- function(fit, X, B = 100) {
  M <- MODELS[[fit$model]]; fp <- fitted_parts(fit, X); n <- length(fp$mu)
  R <- matrix(NA, n, B)
  for (b in 1:B) {
    ys <- pmin(pmax(M$q(runif(n), fp$mu, fp$lam, fit$tau), 1e-8), 1 - 1e-8)
    fb <- fit_qr(ys, X, fit$tau, fit$model, link = fit$link, hessian = FALSE)
    fpb <- fitted_parts(fb, X)
    R[, b] <- sort(qnorm(M$p(ys, fpb$mu, fpb$lam, fit$tau)))
  }
  R
}
pdf("results/fig_quantile_residuals.pdf", width = 11, height = 3.2)
par(mfrow = c(1, 4), mar = c(4, 4, 2, 1))
res_summary <- NULL
for (m in MODS) {
  f <- fit_qr(y, X, 0.5, m, link = "loglog", hessian = FALSE); fp <- fitted_parts(f, X)
  rq_res <- qnorm(MODELS[[m]]$p(y, fp$mu, fp$lam, 0.5))
  R <- env_sim(f, X, B = 100)
  env <- apply(R, 1, quantile, c(0.025, 0.5, 0.975))
  th <- qnorm(ppoints(length(y)))
  out <- mean(sort(rq_res) < env[1, ] | sort(rq_res) > env[3, ])
  sw  <- shapiro.test(rq_res)$p.value
  res_summary <- rbind(res_summary, data.frame(model = m, link = f$link, logLik = round(f$logLik, 2),
                                               prop_outside_env = round(out, 3), shapiro_p = signif(sw, 3),
                                               q01 = round(quantile(rq_res, 0.01), 3),
                                               q99 = round(quantile(rq_res, 0.99), 3)))
  plot(th, sort(rq_res), pch = 3, cex = 0.5, main = m, xlab = "Cuantiles N(0,1)",
       ylab = "Residuo cuantilico", ylim = range(c(env, rq_res)))
  lines(th, env[1, ], col = "blue"); lines(th, env[3, ], col = "blue"); lines(th, env[2, ], lty = 2)
}
dev.off()
cat("\n== 6. Residuos cuantilicos, enlace log-log (tau0 = 0.5) ==\n"); print(res_summary, row.names = FALSE)
write.csv(res_summary, "results/residuals_summary.csv", row.names = FALSE)

## ---------------------------------------------------------------------
## 7. Curvas de centiles desde un unico ajuste + bandas metodo delta
## ---------------------------------------------------------------------
fU <- fit_qr(y, X, tau0_hat["UTPN"], "UTPN")
bmi <- seq(18.5, 29.9, length.out = 60)
cent <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
qdelta <- function(fit, Xn, p) {
  g <- function(th) { f2 <- fit; f2$par <- th; predict_q(f2, Xn, p) }
  est <- g(fit$par); J <- numDeriv::jacobian(g, fit$par)
  se <- sqrt(rowSums((J %*% fit$vcov) * J))
  ## banda en escala logit para respetar (0,1)
  lo <- plogis(qlogis(est) - 1.96 * se / (est * (1 - est)))
  hi <- plogis(qlogis(est) + 1.96 * se / (est * (1 - est)))
  cbind(est = est, lo = lo, hi = hi)
}
## bootstrap parametrico para validar el metodo delta (en un perfil)
boot_check <- function(fit, X, Xn, p, B = 200) {
  fp <- fitted_parts(fit, X)
  qs <- replicate(B, {
    ys <- pmin(pmax(qutpn(runif(nrow(X)), fp$mu, fp$lam, fit$tau), 1e-8), 1 - 1e-8)
    fb <- fit_qr(ys, X, fit$tau, "UTPN", hessian = FALSE)
    predict_q(fb, Xn, p)
  })
  apply(qs, 1, quantile, c(0.025, 0.975))
}
pdf("results/fig_centile_curves.pdf", width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (sx in 1:2) {
  nd <- data.frame(AGE = 46, BMI = bmi, SEX = sx, IPAQ = 0); Xn <- make_X(nd)
  sel <- d$SEX == sx
  plot(d$BMI[sel], y[sel], col = "grey60", pch = 16, cex = 0.6, ylim = c(0, 0.6),
       xlab = "IMC", ylab = "Grasa en brazos (proporcion)",
       main = ifelse(sx == 2, "Hombres (46 anos, sedentarios)", "Mujeres (46 anos, sedentarias)"))
  for (pc in cent) {
    qd <- qdelta(fU, Xn, pc)
    if (pc %in% c(0.10, 0.90))
      polygon(c(bmi, rev(bmi)), c(qd[, "lo"], rev(qd[, "hi"])), col = adjustcolor("steelblue", 0.25), border = NA)
    lines(bmi, qd[, "est"], lwd = ifelse(pc == 0.5, 2, 1))
    text(29.9, tail(qd[, "est"], 1), pc, pos = 4, cex = 0.6, xpd = TRUE)
  }
}
dev.off()
nd1 <- make_X(data.frame(AGE = 46, BMI = c(20, 25, 29), SEX = 1, IPAQ = 0))
dl <- qdelta(fU, nd1, 0.9); bt <- boot_check(fU, X, nd1, 0.9, B = 200)
cat("\n== 7. Q_0.9 para mujeres sedentarias de 46 anos (IMC 20, 25, 29): delta vs bootstrap ==\n")
print(round(cbind(dl, boot_lo = bt[1, ], boot_hi = bt[2, ]), 4))

save(fits, prof, tau0_hat, fz, fU, file = "results/fits_bodyfat.RData")
cat("\nListo.\n")
