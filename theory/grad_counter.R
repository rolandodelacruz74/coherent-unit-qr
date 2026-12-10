source("R/sim_functions.R"); options(warn=-1)
set.seed(3); n <- 400; w <- rexp(n)
f <- function(x) { w2 <- w; w2[which.max(w)] <- x; mean(w2^2) / mean(w2)^2 - 2.001 }
w[which.max(w)] <- uniroot(f, c(0.01, 100))$root
a <- resid(lm(I(w^2) ~ w)); a <- a / sd(a); X <- cbind(1, a)
fl <- fit_ll(w, X, starts=c(-7,-6)); th <- fl$par
for (k in 1:30) { g <- gr_fun(th, w, X)
  H <- optimHess(th, function(t) ll_fun(t, w, X), function(t) gr_fun(t, w, X)); th <- th - solve(H, g) }
cat("theta:", th, " max|grad|:", max(abs(gr_fun(th, w, X))), " gain:", ll_fun(th,w,X) - exp_fit(w,X)$logLik, "\n")
