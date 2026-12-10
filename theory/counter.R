source("R/sim_functions.R"); options(warn = -1)
set.seed(1); found <- 0
for (it in 1:400) {
  n <- 200; w <- rexp(n); R <- mean(w^2) / mean(w)^2
  if (R < 2.0 || R > 2.15) next
  a <- resid(lm(I(w^2) ~ w)); a <- a / sd(a)          # ortogonal a 1 y w; correlacionada con w^2
  X <- cbind(1, a); z <- w
  e <- exp_fit(z, X)                                    # delta_E debe ser 0
  q <- sum(w * a^2) / sum(w); g <- -2 * R * sum(w^2 * a) / sum(w^2)
  f <- fit_ll(z, X, starts = c(-8, -4, -2, -1, 0, 1, 3))
  gap <- f$logLik - e$logLik
  cat(sprintf("R(delta_E)=%.4f  slope_E=%.1e  g^2/(4q)=%.2f  lambda_hat=%7.2f  gap=%.4f %s\n",
              e$R, e$coef[2], g^2 / (4 * q), f$par[3], gap, ifelse(gap > 1e-6 & e$R >= 2, "<== CONTRAEJEMPLO", "")))
  found <- found + 1; if (found >= 8) break
}
