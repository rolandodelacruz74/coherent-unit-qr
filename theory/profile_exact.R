source("R/sim_functions.R"); options(warn = -1)
r <- function(l) { hh <- h(l); (1 + l^2 + l * hh) / (l + hh)^2 }
Dfun <- function(R) { if (R >= 2) return(0)
  l <- uniroot(function(l) r(l) - R, c(-1e4, 60), tol = 1e-14)$root; s <- 1 / (l + h(l))
  -log(s) - pnorm(l, log.p = TRUE) - 0.5 * log(2 * pi) - 0.5 * (R / s^2 - 2 * l / s + l^2) + 1 }
set.seed(1); k <- 0
repeat { n <- 200; w <- rexp(n); R0 <- mean(w^2) / mean(w)^2; if (R0 >= 2 && R0 <= 2.15) { k <- k + 1; if (k == 7) break } }
a <- resid(lm(I(w^2) ~ w)); a <- a / sd(a)
q <- sum(w * a^2) / sum(w); g <- -2 * R0 * sum(w^2 * a) / sum(w^2)
cat("R0 =", R0, " g^2/(4q) =", g^2 / (4 * q), " g =", g, "\n")
lE <- function(t) { wt <- w * exp(-t * a); -n * log(mean(wt)) - n - t * sum(a) }   # profile exponencial
Rt <- function(t) { wt <- w * exp(-t * a); mean(wt^2) / mean(wt)^2 }
ts <- sort(c(seq(-1, 1, by = 0.01), seq(-0.1, 0.1, by = 0.001)))
v <- t(sapply(ts, function(t) { R <- Rt(t); c(t = t, R = R, lE = lE(t) - lE(0), D = n * Dfun(R), lp = lE(t) - lE(0) + n * Dfun(R)) }))
cat("max de l_p(t) - l_E(0):", max(v[, "lp"]), " en t =", v[which.max(v[, "lp"]), "t"], "\n")
print(round(v[v[, "R"] < 2, ][order(-v[v[, "R"] < 2, "lp"])[1:8], ], 6))
## aproximacion local: f(t) = (g t - eps)^2/8 - q t^2/2
eps <- R0 - 2; cat("local f en t* (si g^2>4q crece):", sapply(c(0.05, 0.1, 0.2, 0.5), function(t) n * ((max(0, -g * t - eps))^2 / 8 - q * t^2 / 2)), "\n")
