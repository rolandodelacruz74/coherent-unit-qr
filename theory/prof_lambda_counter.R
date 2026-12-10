## Contraejemplo (Teorema 4): perfil de la log-verosimilitud UTPN en lambda frente a l_E
source("R/sim_functions.R"); options(warn = -1)
set.seed(3); n <- 400; w <- rexp(n)
f <- function(x) { w2 <- w; w2[which.max(w)] <- x; mean(w2^2) / mean(w2)^2 - 2.001 }
w[which.max(w)] <- uniroot(f, c(0.01, 100))$root
a <- resid(lm(I(w^2) ~ w)); a <- a / sd(a); X <- cbind(1, a)
e <- exp_fit(w, X); cat("R =", e$R, " lE =", e$logLik, "\n")
prof <- function(l) { st <- e$coef; st[1] <- st[1] - log(mom(l)$m1)
  o <- optim(st, function(g) -ll_fun(c(g, l), w, X), method = "BFGS", control = list(reltol = 1e-14, maxit = 5000)); -o$value }
for (l in c(-60, -40, -30, -25, -20, -17, -15, -12, -10, -8, -6.94, -5, -3)) cat(sprintf("lambda=%6.2f  l_p - l_E = %+.5f\n", l, prof(l) - e$logLik))
