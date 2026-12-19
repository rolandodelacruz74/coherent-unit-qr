## Verification of Proposition prop:bias (Section 4.4, Proposition S7):
## (1) full-design Cox--Snell bias of lambda-hat equals {p b(lambda) + b0(lambda)}/n for a centered design;
## (2) adding the gradient of -(p/2) log a(lambda) gives {p b_A + b0}/n;
## (3) adding the expected gradient of -(1/2) log det j_dd gives b0/n.
source("R/sim_functions.R")
hp  <- function(l) -h(l) * (l + h(l))
hpp <- function(l) (hp(l + 1e-5) - hp(l - 1e-5)) / 2e-5
Ew  <- function(f, l) integrate(function(w) f(w) * dnorm(w - l) / pnorm(l), 0, Inf, rel.tol = 1e-12)$value
ap  <- function(l) a_prime(l)            # a'(lambda), forma estable de sim_functions.R
bfun  <- function(l) { M <- mom(l); M$m1 * M$m2 / (M$a * M$d) }          # M$d = a v - mu1^2 (estable)
bAfun <- function(l) { M <- mom(l); (M$m1 * M$m2 / M$a - ap(l) / 2) / M$d }
## per-observation derivatives in (eta, lambda): first, second, third
coxsnell <- function(X, l) {
  n <- nrow(X); k <- ncol(X); m <- k + 1
  e_eta <- Ew(function(w) (w^2 - l * w - 1), l)                      # = 0
  # expectations needed
  E <- list(
    k_ee_e = Ew(function(w) -(2 * w^2 - l * w) * (w^2 - l * w - 1), l),
    k_ee_l = Ew(function(w) -(2 * w^2 - l * w) * (w - l - h(l)), l),
    k_el_e = Ew(function(w) -w * (w^2 - l * w - 1), l),
    k_el_l = Ew(function(w) -w * (w - l - h(l)), l),
    k_ll_e = 0, k_ll_l = 0,
    k_eee = Ew(function(w) 4 * w^2 - l * w, l), k_eel = Ew(function(w) w, l),
    k_ell = 0, k_lll = -hpp(l))
  M <- mom(l)
  K <- rbind(cbind(M$a * crossprod(X), M$m1 * colSums(X)), c(M$m1 * colSums(X), n * M$v))
  Ki <- solve(K)
  # build tensors A[s,t,u] = kappa_{st,u} + 0.5 kappa_{stu} summed over observations
  A <- array(0, c(m, m, m))
  for (i in 1:n) {
    xx <- c(X[i, ], NA)  # coefficient vector; NA marks lambda
    typ <- c(rep("e", k), "l")
    cf <- function(j) if (j <= k) X[i, j] else 1
    for (s in 1:m) for (t in 1:m) for (u in 1:m) {
      st <- paste0(sort(c(typ[s], typ[t]), decreasing = FALSE), collapse = "")
      st <- switch(st, ee = "ee", el = "el", le = "el", ll = "ll")
      k21 <- E[[paste0("k_", st, "_", typ[u])]]
      tt <- paste0(sort(c(typ[s], typ[t], typ[u])), collapse = "")
      k3 <- E[[paste0("k_", tt)]]
      A[s, t, u] <- A[s, t, u] + cf(s) * cf(t) * cf(u) * (k21 + 0.5 * k3)
    }
  }
  b <- numeric(m)
  for (r in 1:m) b[r] <- sum(sapply(1:m, function(s) Ki[r, s] * sum(Ki * A[s, , ])))
  # expected-information penalty gradient: -(p/2) a'/a in lambda
  p <- k - 1
  gA <- c(rep(0, k), -(p / 2) * ap(l) / M$a)
  # observed-information penalty: expected psi-gradient of -(1/2) log det j_dd = 0.5 tr{I_dd^{-1} E d_psi l_dd}
  gO <- c(p * (4 * M$m2 - l * M$m1) / (2 * M$a), rep(0, p), p * M$m1 / (2 * M$a))
  list(ml = b[m], adjE = b[m] + (Ki %*% gA)[m], adjO = b[m] + (Ki %*% gO)[m])
}
set.seed(1)
for (l in c(-1, 0.75, 3)) for (p in c(0, 3)) {
  n <- 40; Xt <- if (p > 0) scale(matrix(rnorm(n * p), n), scale = FALSE) else NULL
  X <- cbind(1, Xt)
  cs <- coxsnell(X, l)
  b0 <- coxsnell(matrix(1, n, 1), l)$ml * n
  cat(sprintf("lambda=%5.2f p=%d | n*bias ML=%9.4f  formula p*b+b0=%9.4f | n*bias adjE=%9.4f formula p*bA+b0=%9.4f | n*bias adjO=%9.4f b0=%9.4f\n",
      l, p, n * cs$ml, p * bfun(l) + b0, n * cs$adjE, p * bAfun(l) + b0, n * cs$adjO, b0))
}
cat("\nb0(lambda) values:\n")
for (l in c(-1, 0, 0.75, 2.081, 3)) cat(sprintf("lambda=%6.3f b0=%8.3f b=%8.4f bA=%8.4f\n", l, coxsnell(matrix(1, 10, 1), l)$ml * 10, bfun(l), bAfun(l)))
cat("\nPredicted bias (p*b+b0)/n, lambda=0.75, p=10:", sapply(c(50, 100, 200), function(n) (10 * bfun(0.75) + coxsnell(matrix(1, 10, 1), 0.75)$ml * 10) / n), "\n")
cat("Predicted bias (p*b+b0)/n, lambda=0.75, p=1, n=50:", (bfun(0.75) + coxsnell(matrix(1, 10, 1), 0.75)$ml * 10) / 50, "\n")
cat("p*b/n, lambda=0.75, p=10:", 10 * bfun(0.75) / c(50, 100, 200), "\n")
## ratio |bA/b| over a grid
g <- c(seq(-8, -3, by = 0.005), seq(-3, 10, by = 0.001), seq(10, 40, by = 0.01))
r <- abs(bAfun(g) / bfun(g)); ok <- is.finite(r)
cat("\nmax |bA/b| on [-8,40]:", max(r[ok]), "at", g[ok][which.max(r[ok])], "\n")
for (I in list(c(-8, -3), c(-3, 10), c(10, 40))) { s <- g >= I[1] & g <= I[2] & ok
  cat(sprintf("  on [%g,%g]: max %.4f at %.3f\n", I[1], I[2], max(r[s]), g[s][which.max(r[s])])) }
cat("b, bA at 0:", bfun(0), bAfun(0), "\n")
