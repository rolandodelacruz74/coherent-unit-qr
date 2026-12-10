## Busqueda de contraejemplos a la version global del Teorema 4(i):
## datos con R(delta_E) >= 2 y Gamma < 1 donde el ajuste UTPN supera a la frontera.
source("R/sim_functions.R"); suppressMessages(library(parallel)); options(warn = -1)
Gam <- function(z, X, e) { mu <- exp(drop(X %*% e$coef)); w <- z / mu; x <- X[, -1, drop = FALSE]
  p <- w / sum(w); xb <- colSums(p * x); xc <- sweep(x, 2, xb)
  g <- -2 * e$R * colSums(w^2 * xc) / sum(w^2); Q <- crossprod(xc * sqrt(p)); drop(t(g) %*% solve(Q, g)) / 4 }
gen <- function(n) { k <- sample(6, 1)
  x <- switch(sample(4, 1), rnorm(n), rbinom(n, 1, 0.5), rexp(n), rt(n, 2))
  base <- switch(k, rexp(n), rgamma(n, 0.5), rlnorm(n, 0, 1.2), abs(rnorm(n)) + 1,
                 ifelse(runif(n) < 0.5, 1 + 0.05 * runif(n), rexp(n, 0.2)), rweibull(n, 0.7))
  if (k %in% c(4, 5)) base <- base * exp(runif(1, -2, 2) * x * (runif(1) < 0.5))
  list(z = base * exp(runif(1, -1, 1) * x), X = cbind(1, x)) }
RNGkind("L'Ecuyer-CMRG"); set.seed(11)
res <- do.call(rbind, mclapply(1:2500, function(b) tryCatch({
  n <- sample(c(15, 30, 60), 1); d <- gen(n); e <- exp_fit(d$z, d$X)
  if (e$R < 2) return(NULL)
  f <- fit_ll(d$z, d$X, starts = c(-30, -12, -6, -2, 0, 2, 6))
  c(n = n, R = e$R, G = Gam(d$z, d$X, e), gap = f$logLik - e$logLik, lam = f$par[3]) }, error = function(e) NULL), mc.cores = 4))
res <- as.data.frame(res); cat("datasets con R>=2:", nrow(res), "\n")
cat("con Gamma<1:", sum(res$G < 1), "  de ellos con gap > 1e-5:", sum(res$G < 1 & res$gap > 1e-5), "\n")
cat("con Gamma>1:", sum(res$G > 1), "  de ellos con gap > 1e-5:", sum(res$G > 1 & res$gap > 1e-5), "\n")
print(head(res[order(-res$gap), ], 12)); print(summary(res$G))
write.csv(res, "global_search.csv", row.names = FALSE)
