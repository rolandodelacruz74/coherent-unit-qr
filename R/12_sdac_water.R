# =====================================================================
# Aplicaciones adicionales del paper 1
#  (a) sdac (simplexreg): tasa de recuperacion de celulas CD34+ viables,
#      239 pacientes de trasplante autologo; covariables edad, sexo,
#      protocolo de quimioterapia. Truncacion activa (lambda ~ 1).
#  (b) water (unitquantreg): proporcion de hogares con agua por red,
#      3457 municipios de Brasil; ilustra la no existencia del MLE
#      (Teorema 3) y la eleccion de otro miembro de la clase (UW).
# Datos: copiados de los paquetes CRAN simplexreg y unitquantreg en data/.
# =====================================================================
suppressMessages({library(quantreg); library(numDeriv)})
options(warn = -1); set.seed(2026)
source("R/models.R"); source("R/sim_functions.R")
DX <- "data"
load(file.path(DX, "sdac.rda")); load(file.path(DX, "water.rda")); water <- as.data.frame(water)

loga  <- function(l) log(mom(l)$a)
dloga <- function(l) a_prime(l) / mom(l)$a   # a'(lambda)/a(lambda), forma estable (sim_functions.R)
fit_adj <- function(z, X, p, starts = c(-2, 0, 2, 6)) {
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL; k <- ncol(X)
  obj <- function(t) -(ll_fun(t, z, X) - p / 2 * loga(t[k + 1]))
  grd <- function(t) { g <- -gr_fun(t, z, X); g[k + 1] <- g[k + 1] + p / 2 * dloga(t[k + 1]); g }
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, obj, grd, method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, val = -best$value)
}
dbeta_fit <- function(y, X) {
  nll <- function(t) { mu <- plogis(drop(X %*% t[1:ncol(X)])); ph <- exp(t[ncol(X) + 1])
    -sum(dbeta(y, mu * ph, (1 - mu) * ph, log = TRUE)) }
  o <- optim(c(coef(lm(qlogis(y) ~ X - 1)), log(10)), nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-12))
  list(par = o$par, logLik = -o$value)
}

## =============================== (a) sdac ===============================
y <- sdac$rcd; z <- -log(y); n <- length(y)
Xraw <- data.frame(age = sdac$age, male = (sdac$gender == "M") * 1, chemo = sdac$chemo)
ctr <- colMeans(Xraw); scl <- c(age = 10, male = 1, chemo = 1)       # edad en decadas
Xs <- sweep(sweep(as.matrix(Xraw), 2, ctr), 2, scl, "/"); X <- cbind("(Intercept)" = 1, Xs); k <- ncol(X); p <- k - 1
cat("== (a) sdac: n =", n, " R iid =", round(mean(z^2) / mean(z)^2, 3), " R(delta_E) =", round(R_exp(z, X), 3), "\n")
fM <- fit_ll(z, X); fA <- fit_adj(z, X, p)
V <- info_inv(X, fA$par[k + 1])
tabS <- cbind(ML = fM$par, Adj = fA$par, SE = sqrt(diag(V)), z = fA$par / sqrt(diag(V)))
rownames(tabS) <- c(colnames(X), "lambda"); print(round(tabS, 4))
profA <- function(l) { o <- optim(fA$par[1:k], function(g) -ll_fun(c(g, l), z, X),
                                  function(g) -gr_fun(c(g, l), z, X)[1:k], method = "BFGS")
                       -o$value - p / 2 * loga(l) }
la <- fA$par[k + 1]; dev <- function(l) 2 * (fA$val - profA(l)) - qchisq(.95, 1)
ciL <- c(tryCatch(uniroot(dev, c(la - 30, la))$root, error = function(e) -Inf),
         tryCatch(uniroot(dev, c(la, la + 30))$root, error = function(e) Inf))
cat("IC 95% perfil ajustado lambda:", round(ciL, 3), "  Phi(lambda_hat) =", round(pnorm(la), 3), "\n")
cat("logLik UTPN log-log (escala y):", round(fM$logLik + sum(z), 2), "\n")

## comparacion de modelos y enlaces
llS <- c("UTPN log-log" = fM$logLik + sum(z),
         "UTPN logit"   = fit_qr(y, X, .5, "UTPN", "logit", hessian = FALSE)$logLik,
         "UW log-log"   = fit_qr(y, X, .5, "UW", "loglog", hessian = FALSE)$logLik,
         "UW logit"     = fit_qr(y, X, .5, "UW", "logit", hessian = FALSE)$logLik,
         "UGHN log-log" = fit_qr(y, X, .5, "UGHN", "loglog", hessian = FALSE)$logLik,
         "Kumaraswamy logit" = fit_qr(y, X, .5, "KUMAR", "logit", hessian = FALSE)$logLik,
         "Beta"         = dbeta_fit(y, X)$logLik)
cat("Log-verosimilitud (todos con", k + 1, "parametros):\n"); print(round(sort(llS, decreasing = TRUE), 2))

## residuos cuantilicos UTPN-LL y UW-LL
sig <- exp(drop(X %*% fM$par[1:k])); lam <- fM$par[k + 1]
r_utpn <- qnorm(1 - (pnorm(z / sig - lam) - pnorm(-lam)) / pnorm(lam))
fUW <- fit_qr(y, X, .5, "UW", "loglog", hessian = FALSE); fpu <- fitted_parts(fUW, X)
r_uw <- qnorm(puw(y, fpu$mu, fpu$lam, .5))
cat("Shapiro-Wilk residuos cuantilicos: UTPN-LL p =", signif(shapiro.test(r_utpn)$p.value, 3),
    "  UW-LL p =", signif(shapiro.test(r_uw)$p.value, 3), "\n")

## CV 10-fold x 5: perdida check y cobertura
PS <- c(0.1, 0.25, 0.5, 0.75, 0.9); rows <- list()
for (rr in 1:5) { folds <- sample(rep(1:10, length.out = n))
  for (ff in 1:10) { tr <- folds != ff; te <- !tr; Xt <- X[te, , drop = FALSE]
    fl <- fit_adj(z[tr], X[tr, ], p)
    fu <- fit_qr(y[tr], X[tr, ], .5, "UW", "loglog", hessian = FALSE)
    bb <- dbeta_fit(y[tr], X[tr, ]); mu <- plogis(drop(Xt %*% bb$par[1:k])); ph <- exp(bb$par[k + 1])
    Q <- list("UTPN-LL (single)" = sapply(PS, function(pp) exp(-exp(drop(Xt %*% fl$par[1:k])) * cfun(pp, fl$par[k + 1]))),
              "UW-LL (single)" = sapply(PS, function(pp) predict_q(fu, Xt, pp)),
              "UTPN logit (sep.)" = sapply(PS, function(pp) predict_q(fit_qr(y[tr], X[tr, ], pp, "UTPN", hessian = FALSE), Xt, pp)),
              "Kumaraswamy (sep.)" = sapply(PS, function(pp) predict_q(fit_qr(y[tr], X[tr, ], pp, "KUMAR", hessian = FALSE), Xt, pp)),
              "Beta" = sapply(PS, function(pp) qbeta(pp, mu * ph, (1 - mu) * ph)),
              "Linear QR loglog(y)" = sapply(PS, function(pp) exp(-exp(-drop(Xt %*% coef(rq(-log(z[tr]) ~ X[tr, ] - 1, tau = pp)))))))
    for (mt in names(Q)) for (j in seq_along(PS)) { q <- Q[[mt]][, j]; yy <- y[te]
      rows[[length(rows) + 1]] <- data.frame(method = mt, p = PS[j], pin = mean((yy - q) * (PS[j] - (yy < q))), cov = mean(yy <= q)) }
  } }
cvS <- do.call(rbind, rows)
agg <- aggregate(cbind(pin, cov) ~ method + p, cvS, mean)
cat("\nCV 10-fold x 5, perdida check (x 1e3):\n")
print(round(1e3 * xtabs(pin ~ p + method, agg), 3))
cat("Cobertura:\n"); print(round(xtabs(cov ~ p + method, agg), 3))
write.csv(agg, "results/sdac_cv.csv", row.names = FALSE)

## figura: centiles vs edad por protocolo (hombres), UTPN-LL ajustado con bandas delta
qd <- function(par, I, x, pp) { zeta <- sum(x * par[1:k]) + log(cfun(pp, par[k + 1]))
  q <- qnorm(log(pp) + pnorm(par[k + 1], log.p = TRUE), log.p = TRUE)
  dl <- (1 - exp(log(pp) + dnorm(par[k + 1], log = TRUE) - dnorm(q, log = TRUE))) / cfun(pp, par[k + 1])
  g <- c(x, dl); se <- sqrt(drop(t(g) %*% I %*% g))   # I = inversa de la informacion
  c(exp(-exp(zeta)), exp(-exp(zeta + 1.96 * se)), exp(-exp(zeta - 1.96 * se))) }
I <- info_inv(X, fA$par[k + 1]); ages <- seq(min(sdac$age), max(sdac$age), length.out = 60)
pdf("results/fig_sdac_centiles.pdf", width = 10, height = 4.5); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (ch in 0:1) {
  sel <- sdac$chemo == ch
  plot(sdac$age[sel], y[sel], pch = 16, cex = 0.6, col = "grey55", ylim = c(0.2, 1), xlab = "Age (years)",
       ylab = "Recovery rate of viable CD34+ cells", main = ifelse(ch == 0, "One-day protocol", "Three-day protocol"))
  for (pp in c(0.1, 0.25, 0.5, 0.75, 0.9)) {
    Q <- t(sapply(ages, function(a) qd(fA$par, I, (c(1, a, 1, ch) - c(0, ctr)) / c(1, scl), pp)))
    if (pp %in% c(0.1, 0.9)) polygon(c(ages, rev(ages)), c(Q[, 2], rev(Q[, 3])), col = adjustcolor("steelblue", .25), border = NA)
    lines(ages, Q[, 1], lwd = ifelse(pp == .5, 2, 1)); text(max(ages), tail(Q[, 1], 1), pp, pos = 4, cex = .6, xpd = TRUE)
  }
}
dev.off()

## =============================== (b) water ===============================
yw <- water$phpws; zw <- -log(yw); nw <- length(yw)
Xw <- cbind(1, scale(data.frame(mhdi = water$mhdi, region = water$region, lpop = log(water$pop))))
cat("\n== (b) water: n =", nw, " R iid =", round(mean(zw^2) / mean(zw)^2, 3), " R(delta_E) =", round(R_exp(zw, Xw), 3), "\n")
ge <- glm.fit(Xw, zw, family = Gamma(link = "log")); muE <- ge$fitted.values
llE <- sum(dexp(zw, 1 / muE, log = TRUE)) + sum(zw)                 # escala y (potencia)
## perfil de la verosimilitud UTPN en lambda: crece hacia llE cuando lambda -> -inf
lg <- c(-200, -100, -50, -20, -10, -5, -2, 0, 2)
g0 <- coef(lm(log(zw) ~ Xw - 1))
profW <- sapply(lg, function(l) { st <- g0; st[1] <- g0[1] + log(mean(zw * exp(-drop(Xw %*% g0)))) - log(mom(l)$m1)
  o <- optim(st, function(g) -ll_fun(c(g, l), zw, Xw), function(g) -gr_fun(c(g, l), zw, Xw)[1:4],
             method = "BFGS", control = list(maxit = 5000, reltol = 1e-13)); -o$value + sum(zw) })
cat("Perfil UTPN (log-log) en lambda vs frontera potencia (", round(llE, 2), "):\n")
print(round(rbind(lambda = lg, profile_logLik = profW, gap_to_boundary = profW - llE), 3))
fW <- fit_qr(yw, Xw, .5, "UW", "loglog", hessian = TRUE)
cat("UW log-log: logLik =", round(fW$logLik, 2), "  forma lambda =", round(exp(fW$par[5]), 3),
    " (IC 95%:", round(exp(fW$par[5] + c(-1.96, 1.96) * sqrt(fW$vcov[5, 5])), 3), ")\n")
cat("UW con forma 1 = frontera potencia: logLik =", round(llE, 2), "\n")
save(tabS, llS, agg, ciL, profW, llE, file = "results/sdac_water.RData")
cat("\nListo.\n")
