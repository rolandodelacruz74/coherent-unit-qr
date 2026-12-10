# =====================================================================
# Que modelos de regresion cuantilica unitaria pertenecen a la clase
# potencia-cuantil?  Criterio exacto: el modelo pertenece a la clase sii,
# para cada forma theta fija, -log Y es una familia de escala, lo que
# equivale a que r(p) = log Q_p / log mu no dependa de mu (mu = cuantil tau).
# Se evalua la dispersion relativa max_mu r / min_mu r - 1 sobre una malla.
# =====================================================================
suppressMessages(library(unitquantreg)); options(warn = -1)
source("R/models.R")
## ---- modelos adicionales implementados aqui (parametrizacion cuantil) ----
## unit-gamma (Grassia): -log Y ~ Gamma(theta, rate b); cuantil tau = mu
qugamma <- function(p, mu, theta, tau = 0.5) { b <- qgamma(1 - tau, theta) / (-log(mu)); exp(-qgamma(1 - p, theta) / b) }
## log-Lindley (Gomez-Deniz et al. 2014): -log Y ~ Lindley(theta); un solo parametro, determinado por mu
pLind <- function(x, th) 1 - (1 + th * x / (1 + th)) * exp(-th * x)
qLind <- function(u, th) uniroot(function(x) pLind(x, th) - u, c(0, 1e4 / th), tol = 1e-13)$root
qloglindley <- function(p, mu, theta, tau = 0.5) {     # theta ignorado (no hay forma)
  th <- uniroot(function(t) qLind(1 - tau, t) - (-log(mu)), c(1e-6, 1e6), tol = 1e-13)$root
  sapply(p, function(pp) exp(-qLind(1 - pp, th))) }
## unit-Lindley (Mazucheli et al. 2019): Y = X/(1+X), X ~ Lindley(theta); un parametro, determinado por mu
pUL <- function(y, th) 1 - (1 - th * y / ((1 + th) * (y - 1))) * exp(-th * y / (1 - y))
qUL <- function(u, th) uniroot(function(y) pUL(y, th) - u, c(1e-12, 1 - 1e-12), tol = 1e-14)$root
qulindley <- function(p, mu, theta, tau = 0.5) {
  th <- uniroot(function(t) qUL(tau, t) - mu, c(1e-6, 1e6), tol = 1e-13)$root
  sapply(p, function(pp) qUL(pp, th)) }
## Vasicek (Mazucheli et al. 2022), parametrizacion cuantil
qvasicek <- function(p, mu, theta, tau = 0.5) pnorm(qnorm(mu) + sqrt(theta / (1 - theta)) * (qnorm(p) - qnorm(tau)))
## unit-Rayleigh transmutado (Korkmaz et al. 2021): -log Y ~ Rayleigh transmutado (forma theta en (-1,1))
qtrans_rayleigh <- function(p, mu, theta, tau = 0.5) {
  ## G(x) = 1 - exp(-x^2/(2 s^2)) para X = -log Y;  F_X = (1+th)G - th G^2;  F_Y(y) = 1 - F_X(-log y)
  Ginv <- function(v) if (theta == 0) v else ((1 + theta) - sqrt((1 + theta)^2 - 4 * theta * v)) / (2 * theta)
  xq <- function(u, s) sqrt(-2 * s^2 * log(1 - Ginv(u)))
  s <- (-log(mu)) / xq(1 - tau, 1)
  sapply(p, function(pp) exp(-xq(1 - pp, s))) }
## UTPN y UW de models.R (control)
qutpn_ <- function(p, mu, theta, tau = 0.5) qutpn(p, mu, theta, tau)

cands <- list(
  "Unit-Weibull" = list(q = quweibull, th = c(0.5, 1, 2, 5)),
  "Unit-generalized half-normal (E)" = list(q = qughne, th = c(0.5, 1, 2, 5)),
  "Unit-generalized half-normal (X)" = list(q = qughnx, th = c(0.5, 1, 2, 5)),
  "Unit-Birnbaum-Saunders" = list(q = qubs, th = c(0.3, 0.7, 1.5, 3)),
  "Unit-Burr-XII" = list(q = quburrxii, th = c(0.5, 1, 2, 5)),
  "Unit-Chen" = list(q = quchen, th = c(0.5, 1, 2, 5)),
  "Unit-Gompertz" = list(q = qugompertz, th = c(0.5, 1, 2, 5)),
  "Unit-Gumbel" = list(q = qugumbel, th = c(0.5, 1, 2, 5)),
  "Unit-logistic" = list(q = qulogistic, th = c(0.5, 1, 2, 5)),
  "Johnson SB" = list(q = qjohnsonsb, th = c(0.5, 1, 2, 5)),
  "Arcsecant hyperbolic Weibull" = list(q = qashw, th = c(0.5, 1, 2, 5)),
  "Log-extended exponential-geometric" = list(q = qleeg, th = c(0.5, 1, 2, 5)),
  "Kumaraswamy" = list(q = qkum, th = c(0.5, 1, 2, 5)),
  "Unit-gamma" = list(q = qugamma, th = c(0.5, 1, 2, 5)),
  "Log-Lindley" = list(q = qloglindley, th = 1),
  "Unit-Lindley" = list(q = qulindley, th = 1),
  "Vasicek" = list(q = qvasicek, th = c(0.1, 0.3, 0.6)),
  "Transmuted unit-Rayleigh" = list(q = qtrans_rayleigh, th = c(-0.5, 0, 0.5)),
  "UTPN" = list(q = qutpn_, th = c(-1, 0.75, 3)))
P <- c(0.05, 0.1, 0.25, 0.75, 0.9, 0.95); MU <- c(0.05, 0.2, 0.5, 0.8, 0.95); TAU <- c(0.25, 0.5, 0.75)
res <- do.call(rbind, lapply(names(cands), function(nm) {
  cd <- cands[[nm]]; dev <- 0
  for (th in cd$th) for (tau in TAU) for (p in P) {
    r <- sapply(MU, function(mu) log(cd$q(p, mu, th, tau)) / log(mu))
    r <- r[is.finite(r) & r > 0]; if (length(r) >= 2) dev <- max(dev, max(r) / min(r) - 1)
  }
  data.frame(model = nm, max_rel_dispersion = signif(dev, 3), in_class = dev < 1e-6)
}))
print(res, row.names = FALSE)
write.csv(res, "results/class_membership.csv", row.names = FALSE)

## ---- Modelos adicionales (definiciones tomadas de los articulos originales) ----
## Unit log-log (Korkmaz & Korkmaz 2023): F(y) = exp{1 - beta^{(-log y)^alpha}}, beta > 1, alpha > 0;
## cuantil tau = mu con alpha fija (forma): log beta = log(1 - log tau) / (-log mu)^alpha
qull <- function(p, mu, theta, tau = 0.5) { lb <- log(1 - log(tau)) / (-log(mu))^theta
  exp(-(log(1 - log(p)) / lb)^(1 / theta)) }
## Unit Burr-Hatke (Saglam & Karakaya 2022): F(y) = y^beta / (1 - log y); un parametro, determinado por mu
qubh <- function(p, mu, theta, tau = 0.5) {
  b <- log(1 / (tau * (1 - log(mu)))) / (-log(mu))
  if (b <= 0) return(rep(NA, length(p)))                    # combinacion (mu, tau) fuera del espacio parametrico
  sapply(p, function(pp) tryCatch(uniroot(function(y) b * log(y) - log(1 - log(y)) - log(pp), c(1e-300, 1 - 1e-15), tol = 1e-14)$root,
                                  error = function(e) NA)) }
## Unit NET (Saglam & Karakaya 2024): -log Y ~ NET(lambda, beta, alpha); el modelo publicado liga log(lambda)
## a covariables con (beta, alpha) fijos. Aqui "mu" se usa para indexar lambda (el criterio solo requiere que
## log Q_p / log Q_tau no dependa del parametro ligado a covariables).
FNET <- function(y, l, b, a) 1 - exp(-l * y) * (b^2 + l^2 - a * l^2 * cos(b * y) + a * b * l * sin(b * y)) / (b^2 + (1 - a) * l^2)
qNET <- function(u, l, b, a) uniroot(function(y) FNET(y, l, b, a) - u, c(0, 200 / l), tol = 1e-13)$root
ratio_unet <- function(p, lam, b = 1, a = 0.5, tau = 0.5) qNET(1 - p, lam, b, a) / qNET(1 - tau, lam, b, a)
cands2 <- list("Unit log-log" = list(q = qull, th = c(0.5, 1, 2, 5)),
               "Unit Burr-Hatke" = list(q = qubh, th = 1))
res2 <- do.call(rbind, lapply(names(cands2), function(nm) {
  cd <- cands2[[nm]]; dev <- 0
  for (th in cd$th) for (tau in TAU) for (p in P) {
    r <- sapply(MU, function(mu) log(cd$q(p, mu, th, tau)) / log(mu)); r <- r[is.finite(r) & r > 0]
    if (length(r) >= 2) dev <- max(dev, max(r) / min(r) - 1) }
  data.frame(model = nm, max_rel_dispersion = signif(dev, 3), in_class = dev < 1e-6) }))
## UNET: dispersion del cociente -log Q_p / -log Q_tau al variar lambda (beta, alpha fijos)
dev <- 0
for (b in c(0.5, 1, 2)) for (a in c(-0.5, 0.5)) for (tau in TAU) for (p in P) {
  r <- sapply(c(0.2, 0.5, 1, 2, 5), function(l) ratio_unet(p, l, b, a, tau)); dev <- max(dev, max(r) / min(r) - 1) }
res2 <- rbind(res2, data.frame(model = "Unit NET (published: log lambda linked, beta and alpha fixed)",
                               max_rel_dispersion = signif(dev, 3), in_class = dev < 1e-6))
## UNET con beta/lambda fijo: lambda y beta son tasas de -log Y, por lo que deberia ser miembro
dev2 <- 0
for (rho in c(0.5, 1, 2)) for (a in c(-0.5, 0.5)) for (tau in TAU) for (p in P) {
  r <- sapply(c(0.2, 0.5, 1, 2, 5), function(l) qNET(1 - p, l, rho * l, a) / qNET(1 - tau, l, rho * l, a)); dev2 <- max(dev2, max(r) / min(r) - 1) }
res2 <- rbind(res2, data.frame(model = "Unit NET with beta/lambda fixed", max_rel_dispersion = signif(dev2, 3), in_class = dev2 < 1e-6))
print(res2, row.names = FALSE)
write.csv(rbind(res, res2), "results/class_membership.csv", row.names = FALSE)
