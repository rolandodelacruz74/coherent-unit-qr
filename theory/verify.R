options(digits = 12, warn = -1)
set.seed(3); n <- 400; w <- rexp(n)
setR <- function(w, target) { f <- function(x) { w2 <- w; w2[which.max(w)] <- x; mean(w2^2) / mean(w2)^2 - target }
  w2 <- w; w2[which.max(w)] <- uniroot(f, c(0.01, 100), tol = 1e-15)$root; w2 }
z <- setR(w, 2.001); a <- resid(lm(I(z^2) ~ z)); a <- a / sd(a); X <- cbind(1, a)
## Verosimilitud UTPN exacta (escala z) y exponencial exacta
LU <- function(al, de, la) { eta <- al + de * a; sum(-eta - pnorm(la, log.p = TRUE) + dnorm(z * exp(-eta) - la, log = TRUE)) }
LE <- function(al, de) { eta <- al + de * a; sum(-eta - z * exp(-eta)) }
## MLE exponencial: concava, se maximiza con Newton y se verifica gradiente
oE <- optim(c(log(mean(z)), 0), function(g) -LE(g[1], g[2]), method = "BFGS", control = list(reltol = 1e-16, maxit = 1e5))
cat("Exponencial: delta_E =", oE$par[2], " L_E =", -oE$value, "\n")
wE <- z * exp(-oE$par[2] * a); cat("R(delta_E) =", mean(wE^2) / mean(wE)^2, "\n")
## Ajuste UTPN desde el punto sugerido por el perfil (delta = 0.0068) y desde varios inicios
best <- -Inf
for (de0 in c(0.0068, 0.003, 0.01, -0.005)) for (la0 in c(-50, -30, -20, -10)) {
  v <- z * exp(-de0 * a); s0 <- mean(v) * (-la0)    # sigma ~ m1 / (lambda + h) ~ m1 * |lambda|
  o <- optim(c(log(s0), de0, la0), function(t) -LU(t[1], t[2], t[3]), method = "BFGS", control = list(reltol = 1e-16, maxit = 1e5))
  if (-o$value > best) { best <- -o$value; par <- o$par } }
cat("UTPN: alpha =", par[1], " delta =", par[2], " lambda =", par[3], " L_U =", best, "\n")
cat("L_U - L_E =", best - (-oE$value), "\n")
## gradiente en el optimo (debe ser ~0 si es un maximo interior)
gr <- numDeriv::grad(function(t) LU(t[1], t[2], t[3]), par); cat("gradiente:", gr, "\n")
H <- numDeriv::hessian(function(t) LU(t[1], t[2], t[3]), par); cat("autovalores Hessiano:", eigen(H)$values, "\n")
