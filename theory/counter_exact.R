## Example ex:counter (Section S3.3, Example S2): exact construction with R_n = 2 (Delta = 0, Gamma > 1)
## and the variant with R_n = 2.001 (Delta = 0.001). Reproducible with set.seed(3).
source("R/sim_functions.R"); options(warn = -1)
build <- function(target) {
  set.seed(3); n <- 400; z <- rexp(n); j <- which.max(z)
  S1 <- sum(z[-j]); S2 <- sum(z[-j]^2)
  ## n (S2 + x^2) = target (S1 + x)^2 : quadratic in x, take the larger root
  A <- n - target; B <- -2 * target * S1; C <- n * S2 - target * S1^2
  x <- (-B + sqrt(B^2 - 4 * A * C)) / (2 * A)
  z[j] <- x
  a <- resid(lm(I(z^2) ~ z)); a <- a / sd(a)
  list(z = z, a = a, X = cbind(1, a), n = n, x = x, zmax_orig = NA)
}
analyse <- function(target, full = TRUE) {
  b <- build(target); z <- b$z; a <- b$a; n <- b$n
  R <- mean(z^2) / mean(z)^2
  cat(sprintf("\n=== target R_n = %.3f ===\nreplacement value %.6f (largest of others %.6f)\n", target, b$x, max(z[-which.max(z)])))
  cat(sprintf("R_n = %.15f, Delta = %.3e, sum a = %.2e, sum a z = %.2e\n", R, R - 2, sum(a), sum(a * z)))
  cat(sprintf("Assumption (b): norm of residual of log z on (1, a) = %.4f\n", sqrt(sum(resid(lm(log(z) ~ a))^2))))
  e <- exp_fit(z, b$X); cat(sprintf("numerical delta_E = %.2e (exact value 0 by orthogonality)\n", e$coef[2]))
  pi_ <- z / sum(z); H <- sum(pi_ * (a - sum(pi_ * a))^2)
  q <- 2 * R * (sum(pi_ * a) - sum(z^2 * a) / sum(z^2)); Gam <- q^2 / (4 * H)
  cat(sprintf("q = %.5f, H = %.5f, Gamma = %.5f, corr(a, z^2) = %.4f\n", q, H, Gam, cor(a, z^2)))
  if (!full) return(invisible())
  lE <- -n * log(mean(z)) - n
  ll <- function(th) { ls <- th[1] + a * th[2]; v <- z * exp(-ls)
    sum(dnorm(v - th[3], log = TRUE) - ls - pnorm(th[3], log.p = TRUE)) }
  prof <- function(l) { best <- -Inf
    for (s0 in list(c(log(mean(z) / max(abs(l), 1e-3)), 0), c(log(mean(z)), 0), c(0, 0))) {
      o <- optim(s0, function(g) -ll(c(g, l)), method = "BFGS", control = list(reltol = 1e-15, maxit = 1e4))
      best <- max(best, -o$value) }
    best }
  ## interior maximizer
  o1 <- optim(c(log(mean(z) / 7), 0), function(g) -ll(c(g, -7)), method = "BFGS", control = list(reltol = 1e-15, maxit = 1e4))
  th <- c(o1$par, -7)
  o <- optim(th, function(t) -ll(t), method = "BFGS", control = list(reltol = 1e-16, maxit = 2e4, parscale = c(1, 0.01, 1)))
  th <- o$par
  ng <- function(f, x, h = 1e-6) sapply(seq_along(x), function(i) { e <- rep(0, length(x)); e[i] <- h; (f(x + e) - f(x - e)) / (2 * h) })
  nh <- function(f, x, h = 1e-4) { k <- length(x); M <- matrix(0, k, k)
    for (i in 1:k) for (jj in 1:k) { ei <- rep(0, k); ej <- ei; ei[i] <- h; ej[jj] <- h
      M[i, jj] <- (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h) }; M }
  for (k in 1:15) { g <- ng(ll, th); th <- th - solve(nh(ll, th), g) }
  g <- ng(ll, th); Hh <- nh(ll, th); ev <- eigen(-Hh)
  cat(sprintf("interior maximizer: alpha = %.5f, delta = %.6f, lambda = %.4f\n", th[1], th[2], th[3]))
  cat(sprintf("analytic gradient (gr_fun): max |.| = %.2e\n", max(abs(gr_fun(th, z, b$X)))))
  cat(sprintf("gain ell - ell_E = %.6f, max |gradient| = %.2e\n", ll(th) - lE, max(abs(g))))
  cat("eigenvalues of observed information (alpha, delta, lambda):", sprintf("%.5f", ev$values), "\n")
  cat("eigenvector of smallest eigenvalue:", sprintf("%.4f", ev$vectors[, 3]), "\n")
  eta1 <- -1 / (2 * (exp(th[1]) / mean(z))^2)
  cat(sprintf("eta_1 at interior maximizer (rescaled to m1(delta_E)=1) = %.5f; -Delta/{2(Gamma-1)} = %.5f\n",
      eta1, -(R - 2) / (2 * (Gam - 1))))
  ## profile in lambda against ell_E
  grid <- c(-1000, -200, -100, -60, -40, -30, -20, seq(-18, -3, by = 0.05), -2, -1, 0)
  pv <- sapply(grid, prof) - lE
  pos <- grid[pv > 0]
  cat(sprintf("profile above ell_E on grid points from %.2f to %.2f; max gap %.6f at %.2f\n",
      min(pos), max(pos), max(pv), grid[which.max(pv)]))
  for (l in c(-1000, -200, -100, -60, -40, -30, -20)) cat(sprintf("  lambda = %7.1f  profile - ell_E = %+.3e\n", l, prof(l) - lE))
  ## refine endpoints
  f <- function(l) prof(l) - lE
  if (min(pos) > -18) {   # lower crossing inside the fine part of the grid
    lo <- uniroot(f, c(min(pos) - 0.05, min(pos)), tol = 1e-6)$root
    hi <- uniroot(f, c(max(pos), max(pos) + 0.05), tol = 1e-6)$root
    cat(sprintf("profile exceeds ell_E exactly on (%.3f, %.3f)\n", lo, hi))
  } else {
    hi <- uniroot(f, c(max(pos), max(pos) + 0.05), tol = 1e-6)$root
    cat(sprintf("profile exceeds ell_E on grid points below %.3f down to %.0f\n", hi, min(pos)))
  }
}
analyse(2)
analyse(2.001)
