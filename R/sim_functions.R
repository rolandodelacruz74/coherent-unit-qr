# =====================================================================
# Funciones comunes para la simulacion (modelo UTPN log-log en la
# parametrizacion log sigma_i = x_i' gamma, ver paper 1, Seccion 5)
# =====================================================================
## ---------------------------------------------------------------------
## Momentos de W ~ TPN(1, lambda), evaluacion numericamente estable.
## Para lambda muy negativo, mu1 = lambda + h, mu2 = 1 + lambda*mu1, v = mu2 - mu1^2 y
## sobre todo a*v - mu1^2 (~ 4|lambda|^-6) sufren cancelacion catastrofica si se evaluan
## directamente (error relativo de a*v - mu1^2 ~ 1e13 en lambda = -1000, > 1 ya en lambda = -60).
## Para lambda = -s < LAM_CF se usa la fraccion continua de la razon de Mills
##   Phi(-s)/phi(s) = 1/(s + T1),   T_j = j/(s + T_{j+1})   (recursion hacia atras),
## y, con P_j = T_j T_{j+1} y s T_j = j - P_j, las identidades exactas
##   h = s + T1, mu1 = T1, mu2 = P1, v = T1 (T2 - T1), a = 1 + P1,
##   a v - mu1^2 = T1^2 T2 {2 - 2P1 + 5P2 - 3P4 + P1 P2 - 2 P2 P3 + P3 P4} / s^3,
##   a'(lambda) = P1 (T3 - T1),   2 - r(lambda) = T2 (T3 - T2),
## (de T_j (s + T_{j+1}) = j: T2 - 2 T1 = P1 (T2 - T3), 2 T2 - T3 - T1 = {...}/s^3), que no restan
## cantidades casi iguales. Para lambda >= LAM_CF se usan las formulas directas.
## Validado contra mpmath (80 digitos) en lambda en [-1000, 10]: error relativo maximo
## 2e-13 (a v - mu1^2), 7e-10 (b_A), <= 2e-14 en lo demas. Ver /tmp/claude-0/r5/num/.
## ---------------------------------------------------------------------
LAM_CF <- -1
cf_T <- function(s, J = 5) {                 # T_1..T_J para s > 0 (vector)
  N <- max(60, ceiling(60 + 3000 / min(s)^2))
  T <- matrix(0, length(s), J); t <- 0
  for (j in N:1) { t <- j / (s + t); if (j <= J) T[, j] <- t }
  T
}
## columnas: h, mu1, mu2, v, a, d = a v - mu1^2, ap = a'(lambda), tmr = 2 - r(lambda)
tpn_q <- function(l) {
  out <- matrix(NA_real_, length(l), 8, dimnames = list(NULL, c("h", "m1", "m2", "v", "a", "d", "ap", "tmr")))
  neg <- !is.na(l) & l < LAM_CF; pos <- !is.na(l) & !neg
  if (any(pos)) { x <- l[pos]
    hh <- exp(dnorm(x, log = TRUE) - pnorm(x, log.p = TRUE))
    m1 <- x + hh; m2 <- 1 + x * m1; v <- 1 - hh * m1; a <- 1 + m2
    out[pos, ] <- cbind(hh, m1, m2, v, a, a * v - m1^2, 2 * x + hh - x * hh * m1, 2 - m2 / m1^2) }
  if (any(neg)) { s <- -l[neg]; T <- cf_T(s); P <- T[, 1:4, drop = FALSE] * T[, 2:5, drop = FALSE]
    F <- (2 - 2 * P[, 1] + 5 * P[, 2] - 3 * P[, 4] + P[, 1] * P[, 2] - 2 * P[, 2] * P[, 3] + P[, 3] * P[, 4]) / s^3
    out[neg, ] <- cbind(s + T[, 1], T[, 1], P[, 1], T[, 1] * (T[, 2] - T[, 1]), 1 + P[, 1],
                        T[, 1]^2 * T[, 2] * F, P[, 1] * (T[, 3] - T[, 1]), T[, 2] * (T[, 3] - T[, 2])) }
  out
}
h   <- function(l) unname(tpn_q(l)[, "h"])
logh <- function(l) { neg <- l < LAM_CF; out <- dnorm(l, log = TRUE) - pnorm(l, log.p = TRUE)
  if (any(neg)) out[neg] <- log(-l[neg] + cf_T(-l[neg], 1)[, 1]); out }
mom <- function(l) { Q <- unname(tpn_q(l))
  list(m1 = Q[, 2], m2 = Q[, 3], a = Q[, 5], v = Q[, 4], d = Q[, 6], ap = Q[, 7]) }
a_prime  <- function(l) unname(tpn_q(l)[, "ap"])          # a'(lambda)
info_det <- function(l) unname(tpn_q(l)[, "d"])           # a v - mu1^2
r_ratio  <- function(l) 2 - unname(tpn_q(l)[, "tmr"])     # r(lambda) = mu2/mu1^2
info_exp <- function(X, l) {
  M <- mom(l); s <- colSums(X)
  rbind(cbind(M$a * crossprod(X), M$m1 * s), c(M$m1 * s, nrow(X) * M$v))
}
## Inversa de info_exp por bloques: el complemento de Schur de lambda es
## {n (a v - mu1^2) + mu1^2 (n - 1'P_X 1)}/a, con a v - mu1^2 estable (evita solve() sobre
## una matriz casi singular para lambda muy negativo).
info_inv <- function(X, l) {
  M <- mom(l); n <- nrow(X); s <- colSums(X); G <- solve(crossprod(X))
  Ai <- G / M$a; u <- drop(Ai %*% (M$m1 * s)); q1 <- drop(crossprod(s, G %*% s))
  S <- (n * M$d + M$m1^2 * (n - q1)) / M$a
  rbind(cbind(Ai + tcrossprod(u) / S, -u / S), c(-u / S, 1 / S))
}
rtpn  <- function(n, l) qnorm(runif(n) * pnorm(l) + pnorm(-l)) + l    # TPN(1, l)
cfun  <- function(p, l) l - qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
## log-verosimilitud: para lambda < LAM_CF se usa log phi(w - l) - log Phi(l) = log h(l) + w l - w^2/2
## (identidad exacta), que evita restar dos cantidades de orden l^2/2.
ll_fun <- function(th, z, X) { k <- ncol(X); l <- th[k + 1]
  eta <- drop(X %*% th[1:k]); w <- z * exp(-eta)
  if (l < LAM_CF) return(sum(-eta + logh(l) + w * l - w^2 / 2))
  sum(-eta - pnorm(l, log.p = TRUE) + dnorm(w - l, log = TRUE)) }
## gradiente: w - l - h(l) = w - mu1(l), con mu1 estable
gr_fun <- function(th, z, X) { k <- ncol(X); l <- th[k + 1]
  w <- z * exp(-drop(X %*% th[1:k]))
  c(colSums(X * ((w - l) * w - 1)), sum(w - tpn_q(l)[, "m1"])) }
## Ajuste MV del modelo UTPN log-log sobre z = -log y
fit_ll <- function(z, X, starts = c(-2, 0, 2, 6)) {
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, function(t) -ll_fun(t, z, X), function(t) -gr_fun(t, z, X),
                   method = "BFGS", control = list(maxit = 3000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, logLik = -best$value)
}
## Criterio del Teorema 3: R evaluado en el MLE de la regresion exponencial (log-lineal).
## Se maximiza directamente la log-verosimilitud concava (glm.fit puede no converger).
exp_fit <- function(z, X) {
  nll <- function(g) sum(drop(X %*% g) + z * exp(-drop(X %*% g)))
  gr  <- function(g) colSums(X * (1 - z * exp(-drop(X %*% g))))
  o <- optim(c(log(mean(z)), rep(0, ncol(X) - 1)), nll, gr, method = "BFGS",
             control = list(maxit = 20000, reltol = 1e-15))
  mu <- exp(drop(X %*% o$par)); w <- z / mu
  list(coef = o$par, R = mean(w^2) / mean(w)^2, logLik = -o$value - 0 , grad = max(abs(gr(o$par))))
}
R_exp <- function(z, X) exp_fit(z, X)$R
## Diseno: latentes N(0, intercambiable rho); la mitad continuas, el resto binarias
make_design <- function(n, p, rho) {
  S <- matrix(rho, p, p); diag(S) <- 1
  L <- matrix(rnorm(n * p), n) %*% chol(S)
  kc <- ceiling(p / 2)
  Xt <- L; if (p > kc) Xt[, (kc + 1):p] <- (L[, (kc + 1):p] > 0) * 1
  Xt <- scale(Xt, scale = FALSE)
  list(X = cbind(1, Xt), kc = kc)
}
true_delta <- function(p, kc) {
  s <- rep(c(1, -1), length.out = p) * rep(c(1, 0.6), length.out = p) * 0.5 / sqrt(p)
  if (p > kc) s[(kc + 1):p] <- 2 * s[(kc + 1):p]     # las binarias tienen sd 0.5
  s
}
