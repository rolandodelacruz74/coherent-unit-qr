# =====================================================================
# Inferencia en el modelo UTPN con enlace log-log, parametrizacion
# log sigma_i = x_i' gamma (x_i incluye el intercepto), Z_i = -log Y_i
# ~ TPN(sigma_i, lambda).
#  (I1) Informacion de Fisher esperada en forma cerrada: verificacion
#  (I2) Singularidad cuando lambda -> -infinito
#  (I3) Varianza empirica del MLE vs inversa de la informacion
#  (I4) Eficiencia relativa asintotica frente a Koenker (rq sobre log z)
#  (I5) Cobertura de intervalos delta para Q_p(x)
#  (I6) Aplicacion bodyfat: ajuste, centiles con bandas, delta vs bootstrap
# Uso: Rscript R/05_inference.R (desde code/)
# =====================================================================
suppressMessages({library(quantreg); library(numDeriv)})
options(warn = -1); set.seed(20261030)
dir.create("results", showWarnings = FALSE)

## h, mom, info_exp, info_inv: versiones numericamente estables de sim_functions.R
source("R/sim_functions.R")
rtpn <- function(n, l) qnorm(runif(n) * pnorm(l) + pnorm(-l)) + l   # TPN(1, l)
## c_lambda(p) = lambda - Phi^{-1}(p Phi(lambda)) y su derivada en lambda
cfun  <- function(p, l) l - qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
dlogc <- function(p, l) { q <- qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
                          (1 - exp(log(p) + dnorm(l, log = TRUE) - dnorm(q, log = TRUE))) / cfun(p, l) }

## log-verosimilitud (escala z) y gradiente analitico: ll_fun y gr_fun de sim_functions.R (evaluacion estable);
## ajuste por BFGS seguido de refinamiento de Newton / raiz de la puntuacion del perfil (polish_functions.R)
source("R/polish_functions.R")
fit_ll <- function(z, X, starts = c(-2, 0, 2, 6)) {
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL
  for (l0 in starts) {
    st <- c(g0, l0)   # intercepto ajustado para que E(W) = m1(l0) concuerde con los datos
    st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, function(t) -ll_fun(t, z, X), function(t) -gr_fun(t, z, X),
                   method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, logLik = -best$value)
}
## ajuste del modelo frontera (exponencial para z) maximizando la log-verosimilitud concava
exp_fit <- function(z, X) {
  nll <- function(g) sum(drop(X %*% g) + z * exp(-drop(X %*% g)))
  gr  <- function(g) colSums(X * (1 - z * exp(-drop(X %*% g))))
  o <- optim(c(log(mean(z)), rep(0, ncol(X) - 1)), nll, gr, method = "BFGS",
             control = list(maxit = 20000, reltol = 1e-15))
  list(coef = o$par, logLik = -o$value)
}
## criterio de verosimilitud (Seccion 6.1): el MLE existe si ell(ajuste) > ell_E(delta_E) + 1e-6
## (32_hier_existence.R verifica que en I3 e I5 todas las replicas excluidas tienen R(delta_E) >= 2 y que
##  la malla del perfil no encuentra puntos sobre ell_E + 1e-6: coincide con la clasificacion jerarquica)
exists_lik <- function(f, z, X) f$logLik > exp_fit(z, X)$logLik + 1e-6
## clasificacion jerarquica (Seccion 6.1): (i) R(delta_E) < 2, o (ii) criterio de verosimilitud; si el estimador
## existe, la salida de BFGS se refina hasta max|puntuacion| < 1e-10 (aceptado solo si ell no disminuye)
fit_hier <- function(z, X) { f <- fit_ll(z, X); e <- exp_fit(z, X)
  w <- z * exp(-drop(X %*% e$coef)); R <- mean(w^2) / mean(w)^2
  ex <- R < 2 || f$logLik > e$logLik + 1e-6
  if (ex) { p <- polish(f$par, z, X); f$par <- p$th; f$logLik <- p$f; f$maxg <- p$maxg; f$acc <- p$acc }
  f$ex <- ex; f$R <- R; f }

## ---------------- I1: informacion esperada vs Monte Carlo -------------
cat("== I1: informacion esperada (formula) vs -E[Hessiano] por Monte Carlo ==\n")
n <- 200; X <- cbind(1, rnorm(n), rbinom(n, 1, 0.4)); gam <- c(-0.5, 0.4, -0.3)
for (l in c(-1, 0.75, 3)) {
  th <- c(gam, l)
  H <- Reduce(`+`, lapply(1:200, function(b) {
    z <- exp(drop(X %*% gam)) * rtpn(n, l)
    -numDeriv::jacobian(function(t) gr_fun(t, z, X), th) })) / 200
  I <- info_exp(X, l)
  cat(sprintf("lambda=%5.2f  max error relativo = %.4f\n", l, max(abs(H - I)) / max(abs(I))))
}

## ---------------- I2: determinante de la informacion iid ---------------
cat("\n== I2: det de la informacion por observacion (log sigma, lambda), a*v - m1^2 ==\n")
lg <- c(-20, -10, -5, -2, -1, 0, 0.75, 3, 6, 10)
print(round(rbind(lambda = lg, det = info_det(lg),
                  lambda4_det = lg^4 * info_det(lg)), 5))

## ---------------- I3: varianza del MLE vs inversa de la informacion ----
cat("\n== I3: sd empirica del MLE vs sd asintotica (n = 200, covariable centrada) ==\n")
Xc <- cbind(1, scale(X[, 2], scale = FALSE), X[, 3] - mean(X[, 3]))
for (l in c(-1, 0.75, 3)) {
  est <- t(replicate(400, { z <- exp(drop(Xc %*% gam)) * rtpn(n, l); f <- fit_hier(z, Xc)
                            c(f$par, f$ex) }))
  ok  <- est[, 5] == 1; est <- est[, 1:4]
  sda <- sqrt(diag(info_inv(Xc, l)))
  cat(sprintf("lambda=%5.2f  inexistentes=%3d  sd emp: %s\n                              sd asin: %s\n", l, sum(!ok),
              paste(sprintf("%.4f", apply(est[ok, ], 2, sd)), collapse = " "),
              paste(sprintf("%.4f", sda), collapse = " ")))
}
cat("Inversa de la informacion con covariables centradas (lambda=0.75): bloque pendientes-lambda\n")
print(round(info_inv(Xc, 0.75)[2:4, 2:4], 6))

## ---------------- I4: ARE frente a Koenker ------------------------------
## log Z = x'gamma + eps, eps = log W, W ~ TPN(1, lambda): modelo de localizacion.
## rq de log z a nivel q = 1 - p estima x'gamma + log c_lambda(p).
fW   <- function(w, l) dnorm(w - l) / pnorm(l)
fdens_eps <- function(p, l) { cc <- cfun(p, l); fW(cc, l) * cc }   # f_eps en el cuantil
are_slope <- function(p, l) mom(l)$a * p * (1 - p) / fdens_eps(p, l)^2
are_quant <- function(p, l) {         # cuantil en x = media (covariables centradas, D = I)
  M <- mom(l); I2 <- matrix(c(M$a, M$m1, M$m1, M$v), 2)   # bloque (intercepto, lambda)
  g <- c(1, dlogc(p, l)); vml <- drop(t(g) %*% solve(I2) %*% g)
  (p * (1 - p) / fdens_eps(p, l)^2) / vml
}
pg <- c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95); lams <- c(-1, 0.75, 3, 6)
tabA <- rbind(do.call(rbind, lapply(lams, function(l) c(lambda = l, type = 1, sapply(pg, are_slope, l = l)))),
              do.call(rbind, lapply(lams, function(l) c(lambda = l, type = 2, sapply(pg, are_quant, l = l)))))
colnames(tabA) <- c("lambda", "type", paste0("p", pg))
cat("\n== I4: ARE (var rq / var MLE). type 1 = pendientes, type 2 = cuantil en la media ==\n")
print(round(tabA, 3)); write.csv(tabA, "results/are_koenker.csv", row.names = FALSE)

pdf("results/fig_are.pdf", width = 9, height = 3.6); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
pp <- seq(0.02, 0.98, by = 0.01); cols <- c("black", "steelblue", "darkorange", "forestgreen")
for (ty in 1:2) {
  f <- if (ty == 1) are_slope else are_quant
  M <- sapply(lams, function(l) sapply(pp, f, l = l))
  matplot(pp, M, type = "l", lty = 1, col = cols, log = "y", xlab = expression("quantile level " * tau), ylab = "ARE",
          main = ifelse(ty == 1, "Slopes", "Conditional quantile at the mean covariate"))
  abline(h = 1, lty = 3); legend("top", legend = sapply(lams, function(l) as.expression(bquote(lambda == .(l)))), col = cols, lty = 1, cex = 0.7, bty = "n")
}
dev.off()

## validacion por simulacion de la ARE de la pendiente (lambda = 0.75, n = 500)
cat("\nValidacion ARE pendiente (lambda = 0.75, n = 500, 400 replicas):\n")
n2 <- 500; x2 <- rnorm(n2); X2 <- cbind(1, x2 - mean(x2))
sim <- t(replicate(400, { z <- exp(drop(X2 %*% c(-0.5, 0.4))) * rtpn(n2, 0.75)
  c(mle = fit_ll(z, X2)$par[2],
    rq50 = coef(rq(log(z) ~ X2 - 1, tau = 0.5))[2], rq90 = coef(rq(log(z) ~ X2 - 1, tau = 0.1))[2]) }))
cat(sprintf("  p=0.5: empirica %.3f  teorica %.3f\n", var(sim[, 2]) / var(sim[, 1]), are_slope(0.5, 0.75)))
cat(sprintf("  p=0.9: empirica %.3f  teorica %.3f\n", var(sim[, 3]) / var(sim[, 1]), are_slope(0.9, 0.75)))

## ---------------- I5: cobertura de intervalos delta para Q_p(x) ---------
qdelta_ll <- function(par, V, x, p) {   # intervalo en escala zeta = log(-log Q); V = inversa de la informacion
  k <- length(x); zeta <- sum(x * par[1:k]) + log(cfun(p, par[k + 1]))
  g <- c(x, dlogc(p, par[k + 1])); se <- sqrt(drop(t(g) %*% V %*% g))
  ## Q = exp(-exp(zeta)) es decreciente en zeta
  c(est = exp(-exp(zeta)), lo = exp(-exp(zeta + 1.96 * se)), hi = exp(-exp(zeta - 1.96 * se)))
}
cat("\n== I5: cobertura de IC 95% delta para Q_p(x), x en la media y en el percentil 95 de x ==\n")
for (l in c(-1, 0.75, 3)) for (nn in c(50, 200)) {
  x <- rnorm(nn); Xs <- cbind(1, x - mean(x)); gtrue <- c(-1, 0.5)
  xe <- rbind(c(1, 0), c(1, quantile(x - mean(x), 0.95)))
  cov <- replicate(500, {
    z <- exp(drop(Xs %*% gtrue)) * rtpn(nn, l); f <- fit_hier(z, Xs)
    if (!f$ex) return(c(rep(NA, 6), f$par[3] < -30, NA, NA))   # MLE no existe (clasificacion jerarquica)
    I <- info_inv(Xs, f$par[3])   # inversa estable de la informacion esperada
    c(unlist(lapply(c(0.1, 0.5, 0.9), function(p) sapply(1:2, function(j) {
      tr <- exp(-exp(sum(xe[j, ] * gtrue)) * cfun(p, l))
      ci <- tryCatch(qdelta_ll(f$par, I, xe[j, ], p), error = function(e) c(lo = NA, hi = NA))
      isTRUE(ci["lo"] <= tr & tr <= ci["hi"]) }))), f$par[3] < -30, f$maxg, f$acc) })   # informacion singular: no cubre
  cat(sprintf("lambda=%5.2f n=%3d  inexistentes=%3d  cobertura (p=.1,.5,.9 x media/p95): %s\n", l, nn,
              sum(is.na(cov[1, ])), paste(sprintf("%.3f", rowMeans(cov[1:6, ], na.rm = TRUE)), collapse = " ")))
  cat(sprintf("                     lambda-hat < -30: %d (de ellos inexistentes: %d); max|puntuacion| %.1e, no aceptados %d\n",
              sum(cov[7, ] == 1), sum(cov[7, ] == 1 & is.na(cov[1, ])), max(cov[8, ], na.rm = TRUE), sum(cov[9, ] == 0, na.rm = TRUE)))
}

## ---------------- I6: bodyfat ------------------------------------------
load("data/bodyfat.rda"); d <- bodyfat; z <- -log(d$ARMS)
Xb <- cbind(1, AGEc = (d$AGE - mean(d$AGE)) / 10, BMIc = d$BMI - mean(d$BMI),
            MALE = d$SEX == 2, IPAQ1 = d$IPAQ == 1, IPAQ2 = d$IPAQ == 2) * 1
Xb[, 4:6] <- sweep(Xb[, 4:6], 2, colMeans(Xb[, 4:6]))      # centrar tambien las dummies
fb <- fit_ll(z, Xb); Ib <- info_exp(Xb, fb$par[7])
cat("\n== I6: bodyfat, UTPN log-log (log sigma = x'gamma, covariables centradas) ==\n")
cat("logLik escala y:", round(fb$logLik + sum(z), 3), "\n")   # f_Y = f_Z / y, log y = -z
Vb <- info_inv(Xb, fb$par[7]); Hb <- -numDeriv::jacobian(function(t) gr_fun(t, z, Xb), fb$par)
tab6 <- cbind(est = fb$par, se_esperada = sqrt(diag(Vb)), se_observada = sqrt(diag(solve(Hb))))
rownames(tab6) <- c(colnames(Xb)[1:6], "lambda"); rownames(tab6)[1] <- "(Intercept)"
print(round(tab6, 4))
cat("Correlacion asintotica entre lambda y las pendientes (debe ser 0):",
    round(max(abs(cov2cor(Vb)[7, 2:6])), 6), "\n")

## centiles para mujeres/hombres sedentarios de 46 anos, en funcion del IMC
mk <- function(age, bmi, male) { x <- c(1, (age - mean(d$AGE)) / 10, bmi - mean(d$BMI), male, 0, 0)
  x[4:6] <- x[4:6] - colMeans((cbind(d$SEX == 2, d$IPAQ == 1, d$IPAQ == 2)) * 1); x }
bmi <- seq(18.5, 29.9, length.out = 60); cent <- c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95)
pdf("results/fig_centiles_loglog.pdf", width = 10, height = 4.5); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (male in 0:1) {
  sel <- (d$SEX == 2) == male
  plot(d$BMI[sel], d$ARMS[sel], col = "grey60", pch = 16, cex = 0.6, ylim = c(0, 0.6),
       xlab = "Body mass index", ylab = "Proportion of fat in the arms",
       main = ifelse(male == 1, "Men (aged 46, sedentary)", "Women (aged 46, sedentary)"))
  for (p in cent) {
    Q <- t(sapply(bmi, function(b) qdelta_ll(fb$par, Vb, mk(46, b, male), p)))
    if (p %in% c(0.1, 0.9)) polygon(c(bmi, rev(bmi)), c(Q[, "lo"], rev(Q[, "hi"])),
                                    col = adjustcolor("steelblue", 0.25), border = NA)
    lines(bmi, Q[, "est"], lwd = ifelse(p == 0.5, 2, 1))
    text(29.9, tail(Q[, "est"], 1), p, pos = 4, cex = 0.6, xpd = TRUE)
  }
}
dev.off()
## delta vs bootstrap parametrico
xs <- lapply(c(20, 25, 29), function(b) mk(46, b, 0))
dl <- t(sapply(xs, function(x) qdelta_ll(fb$par, Vb, x, 0.9)))
bt <- replicate(300, { zs <- exp(drop(Xb %*% fb$par[1:6])) * rtpn(nrow(Xb), fb$par[7]); fs <- fit_ll(zs, Xb)
  sapply(xs, function(x) exp(-exp(sum(x * fs$par[1:6])) * cfun(0.9, fs$par[7]))) })
cat("\nQ_0.9 mujeres sedentarias 46 anos (IMC 20, 25, 29): delta vs bootstrap percentil\n")
print(round(cbind(dl, boot_lo = apply(bt, 1, quantile, 0.025), boot_hi = apply(bt, 1, quantile, 0.975)), 4))
cat("\nListo.\n")
