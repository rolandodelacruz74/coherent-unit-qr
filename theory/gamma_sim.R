source("R/sim_functions.R"); options(warn = -1); set.seed(11)
Gam <- function(z, X) {
  e <- exp_fit(z, X); Xt <- X[, -1, drop = FALSE]; w <- z * exp(-drop(Xt %*% e$coef[-1]))
  R <- mean(w^2) / mean(w)^2; p1 <- w / sum(w); p2 <- w^2 / sum(w^2)
  g <- R * (-2 * colSums(p2 * Xt) + 2 * colSums(p1 * Xt))
  xb <- colSums(p1 * Xt); Q <- crossprod(Xt * sqrt(p1)) - tcrossprod(xb)
  c(R = R, Gamma = drop(t(g) %*% solve(Q, g)) / 4) }
out <- NULL
for (p in c(1, 5, 10)) for (n in c(50, 200)) {
  D <- make_design(n, p, 0); X <- D$X; del <- true_delta(p, D$kc)
  G <- t(replicate(3000, { z <- exp(drop(X %*% c(-1, del))) * rtpn(n, -1); Gam(z, X) }))
  near <- G[G[, "R"] > 1.8 & G[, "R"] < 2.3, , drop = FALSE]
  out <- rbind(out, data.frame(p = p, n = n, n_near2 = nrow(near), Gamma_median = median(near[, "Gamma"]),
                               Gamma_q99 = quantile(near[, "Gamma"], .99), Gamma_max = max(near[, "Gamma"]),
                               prop_Gamma_gt1 = mean(near[, "Gamma"] > 1))) }
print(out, digits = 3)
