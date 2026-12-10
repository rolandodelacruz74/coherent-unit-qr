options(warn = -1)
## psi(eta) = log int_0^inf exp(eta1 z^2 + eta2 z) dz, eta1 < 0 (integracion numerica estable)
## psi = 0.5 log(pi/(-e1)) + log M(x) - 0.5 log(2 pi),  x = e2 / sqrt(-2 e1),  M = Phi/phi (razon de Mills)
logM <- function(x) ifelse(x > -30, pnorm(x, log.p = TRUE) - dnorm(x, log = TRUE),
                           -log(-x) + log1p(-1/x^2 + 3/x^4 - 15/x^6 + 105/x^8 - 945/x^10))
psi <- function(e1, e2) { x <- e2 / sqrt(-2 * e1); 0.5 * log(pi / (-e1)) + logM(x) - 0.5 * log(2 * pi) }
## sup_eta {eta1 R + eta2 - psi} + 1  (m1 = 1, m2 = R); parametrizacion eta1 = -exp(u)
Dnat <- function(R) {
  f <- function(th) { e1 <- -exp(th[1]); -(e1 * R + th[2] - psi(e1, th[2])) }
  best <- Inf
  for (u0 in c(-12, -8, -5, -2, 0)) { o <- optim(c(u0, -1), f, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
    best <- min(best, o$value) }
  max(0, -best + 1) }
cat("D(R) / (2-R)^2:", sapply(c(1.9, 1.99, 1.995), function(R) Dnat(R) / (2 - R)^2), "\n")
## Datos: w exponencial; luego se ajusta una observacion para que R0 = 2 + eps
set.seed(3); n <- 400; w <- rexp(n)
setR <- function(w, target) { f <- function(x) { w2 <- w; w2[which.max(w)] <- x; mean(w2^2) / mean(w2)^2 - target }
  w2 <- w; w2[which.max(w)] <- uniroot(f, c(0.01, 100))$root; w2 }
for (eps in c(0.02, 0.005, 0.001)) {
  w2 <- setR(w, 2 + eps); a <- resid(lm(I(w2^2) ~ w2)); a <- a / sd(a)
  R0 <- mean(w2^2) / mean(w2)^2; q <- sum(w2 * a^2) / sum(w2); g <- -2 * R0 * sum(w2^2 * a) / sum(w2^2)
  lE <- function(t) { wt <- w2 * exp(-t * a); -n * log(mean(wt)) - t * sum(a) }
  Rt <- function(t) { wt <- w2 * exp(-t * a); mean(wt^2) / mean(wt)^2 }
  sgn <- -sign(g); ts <- sgn * seq(0, 6 * eps / abs(g) + 0.02, length.out = 60)
  lp <- sapply(ts, function(t) { R <- Rt(t); lE(t) - lE(0) + if (R < 2) n * Dnat(R) else 0 })
  cat(sprintf("eps=%.3f R0=%.4f g^2/(4q)=%.2f  max[l_p(t)-l_E(0)] = %.3e en t=%.4f (R=%.4f)\n",
              eps, R0, g^2 / (4 * q), max(lp), ts[which.max(lp)], Rt(ts[which.max(lp)])))
}
