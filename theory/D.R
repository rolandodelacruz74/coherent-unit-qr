h <- function(l) exp(dnorm(l, log = TRUE) - pnorm(l, log.p = TRUE))
r <- function(l) { hh <- h(l); (1 + l^2 + l * hh) / (l + hh)^2 }
kappa <- function(R) {  # max loglik por obs con m1 = 1, m2 = R
  l <- uniroot(function(l) r(l) - R, c(-200, 50), tol = 1e-14)$root; s <- 1 / (l + h(l))
  -log(s) - pnorm(l, log.p = TRUE) - 0.5 * log(2 * pi) - 0.5 * (R / s^2 - 2 * l / s + l^2) }
for (e in c(0.3, 0.1, 0.03, 0.01, 0.003)) { R <- 2 - e; D <- kappa(R) + 1
  l <- uniroot(function(l) r(l) - R, c(-200, 50), tol = 1e-14)$root
  cat(sprintf("eps=%.3f  lambda=%8.3f  D=%.3e  D/eps^2=%.4f  D/eps^3=%.4f\n", e, l, D, D/e^2, D/e^3)) }
