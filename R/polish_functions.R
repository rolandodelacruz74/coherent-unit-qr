## (requires sim_functions.R: ll_fun, gr_fun, tpn_q, mom, a_prime)
## Polishing of maximum likelihood / adjusted-likelihood estimates (UTPN log-log model)
## Newton's method with the analytic observed information (stable moment functions), step halving,
## stopping when max|score| < TOL; fallback: root of the profile score in lambda (gamma profiled out by
## Newton's method). Accepted only if the objective does not decrease.
TOL <- 1e-10
dloga <- function(l) a_prime(l) / mom(l)$a
obj_fun <- function(th, z, X, pen = 0) { k <- ncol(X); ll_fun(th, z, X) - if (pen > 0) pen / 2 * log(mom(th[k + 1])$a) else 0 }
score_fun <- function(th, z, X, pen = 0) { k <- ncol(X); g <- gr_fun(th, z, X)
  if (pen > 0) g[k + 1] <- g[k + 1] - pen / 2 * dloga(th[k + 1]); g }
hess_fun <- function(th, z, X, pen = 0) { k <- ncol(X); l <- th[k + 1]; n <- nrow(X)
  w <- z * exp(-drop(X %*% th[1:k]))
  Hgg <- -crossprod(X, X * (w * (2 * w - l))); Hgl <- -colSums(X * w)
  Hll <- -n * tpn_q(l)[, "v"]
  if (pen > 0) { e <- 1e-5 * max(1, abs(l)); Hll <- Hll - pen / 2 * (dloga(l + e) - dloga(l - e)) / (2 * e) }
  rbind(cbind(Hgg, Hgl), c(Hgl, Hll)) }
newton_full <- function(th, z, X, pen = 0, maxit = 60) {
  f <- obj_fun(th, z, X, pen); g <- score_fun(th, z, X, pen)
  for (it in 1:maxit) {
    if (max(abs(g)) < TOL) break
    H <- hess_fun(th, z, X, pen)
    st <- tryCatch(solve(H, g), error = function(e) NULL); if (is.null(st) || any(!is.finite(st))) break
    t <- 1; ok <- FALSE
    for (hh in 1:40) { tn <- th - t * st; fn <- obj_fun(tn, z, X, pen)
      if (is.finite(fn) && fn >= f - 1e-12 * max(1, abs(f))) { ok <- TRUE; break }; t <- t / 2 }
    if (!ok) break
    th <- tn; f <- fn; g <- score_fun(th, z, X, pen)
  }
  list(th = th, f = f, maxg = max(abs(g)), it = it) }
## gamma at fixed lambda (Newton, step halving)
inner_g <- function(l, z, X, g) { f <- ll_fun(c(g, l), z, X)
  for (it in 1:200) { w <- z * exp(-drop(X %*% g)); gr <- colSums(X * ((w - l) * w - 1))
    if (max(abs(gr)) < 1e-12) break
    H <- -crossprod(X, X * (w * (2 * w - l))); st <- tryCatch(solve(H, gr), error = function(e) NULL)
    if (is.null(st)) break; t <- 1; ok <- FALSE
    for (hh in 1:40) { gn <- g - t * st; fn <- ll_fun(c(gn, l), z, X); if (is.finite(fn) && fn >= f - 1e-12 * max(1, abs(f))) { ok <- TRUE; break }; t <- t / 2 }
    if (!ok) break; if (max(abs(gn - g)) < 1e-15 * (1 + max(abs(g)))) { g <- gn; break }; g <- gn; f <- fn }
  g }
profile_root <- function(th, z, X, pen = 0) { k <- ncol(X); l0 <- th[k + 1]; gcur <- th[1:k]
  S <- function(l) { gg <- inner_g(l, z, X, gcur); gcur <<- gg; w <- z * exp(-drop(X %*% gg))
    sum(w - tpn_q(l)[, "m1"]) - if (pen > 0) pen / 2 * dloga(l) else 0 }
  s0 <- S(l0); if (s0 == 0) return(th)
  ## bracket: the profile score is positive to the left of the maximizer, negative to the right
  stp <- 0.01 * max(1, abs(l0)); a <- l0; b <- l0; sa <- s0; sb <- s0; it <- 0
  if (s0 > 0) { while (sb > 0 && it < 60) { a <- b; sa <- sb; b <- b + stp; stp <- stp * 2; sb <- S(b); it <- it + 1 } }
  else { while (sa < 0 && it < 60) { b <- a; sb <- sa; a <- a - stp; stp <- stp * 2; sa <- S(a); it <- it + 1 } }
  if (!(sa > 0 && sb < 0)) return(NULL)
  r <- uniroot(S, c(a, b), f.lower = sa, f.upper = sb, tol = 1e-14 * max(1, abs(l0)), maxiter = 200)
  l <- r$root; g <- inner_g(l, z, X, gcur); c(g, l) }
polish <- function(th, z, X, pen = 0) {
  f0 <- obj_fun(th, z, X, pen)
  r <- newton_full(th, z, X, pen); meth <- "newton"
  if (r$maxg >= TOL) { tp <- profile_root(r$th, z, X, pen)
    if (!is.null(tp)) { tp2 <- newton_full(tp, z, X, pen, maxit = 5)
      if (tp2$f >= r$f - 1e-12 * abs(r$f)) { r <- tp2; meth <- "profile" } } }
  acc <- is.finite(r$f) && r$f >= f0 - 1e-12 * max(1, abs(f0))
  list(th = if (acc) r$th else th, f = if (acc) r$f else f0, f0 = f0, maxg = r$maxg, acc = acc, meth = meth,
       maxg0 = max(abs(score_fun(th, z, X, pen)))) }
