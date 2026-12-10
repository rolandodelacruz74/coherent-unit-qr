source("R/sim_functions.R"); options(warn = -1)
Gam <- function(z, X) {
  e <- exp_fit(z, X); Xt <- X[, -1, drop = FALSE]; w <- z * exp(-drop(Xt %*% e$coef[-1]))
  R <- mean(w^2) / mean(w)^2; p1 <- w / sum(w); p2 <- w^2 / sum(w^2)
  g <- R * (-2 * colSums(p2 * Xt) + 2 * colSums(p1 * Xt))
  xb <- colSums(p1 * Xt); Q <- crossprod(Xt * sqrt(p1)) - tcrossprod(xb)
  c(R = R, Gamma = drop(t(g) %*% solve(Q, g)) / 4) }
load("data/water.rda"); w <- as.data.frame(water); z <- -log(w$phpws)
X <- cbind(1, scale(data.frame(mhdi = w$mhdi, region = w$region, lpop = log(w$pop))))
print(Gam(z, X))
## contraejemplo
set.seed(3); n <- 400; ww <- rexp(n)
f <- function(x) { w2 <- ww; w2[which.max(ww)] <- x; mean(w2^2) / mean(w2)^2 - 2.001 }
ww[which.max(ww)] <- uniroot(f, c(0.01, 100), tol = 1e-15)$root
a <- resid(lm(I(ww^2) ~ ww)); a <- a / sd(a); print(Gam(ww, cbind(1, a)))
