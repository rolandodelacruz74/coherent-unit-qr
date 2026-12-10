# =====================================================================
# Body fat data: UTPN log-log fits at tau0 in {0.1, 0.25, 0.5, 0.75, 0.9}
# (Corollary cor:loglog(c): the maximizers define the same model).
# Each solution of fit_qr() is polished to convergence by four further
# BFGS runs with a numDeriv gradient; the fits are compared before and after.
# Usage (from the repository root): Rscript R/30_tau0_loglog.R
# =====================================================================
suppressMessages(library(numDeriv)); source("R/models.R"); options(warn = -1)
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS
X <- cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))
TAUS <- c(0.1, 0.25, 0.5, 0.75, 0.9)
res <- t(sapply(TAUS, function(t) {
  f <- fit_qr(y, X, t, "UTPN", link = "loglog", hessian = FALSE); o <- f
  for (k in 1:4) o <- optim(o$par, f$nll, function(u) numDeriv::grad(f$nll, u), method = "BFGS",
                            control = list(maxit = 10000, reltol = 1e-16))
  c(tau0 = t, raw_logLik = f$logLik, raw = f$par[2:7], logLik = -o$value, o$par,
    max_abs_grad = max(abs(numDeriv::grad(f$nll, o$par))))
}))
options(width = 220)
cat("== fit_qr() solutions (raw.*) and polished solutions ==\n"); print(signif(res, 10))
rng <- function(M) apply(M, 2, function(v) diff(range(v)))
raw <- res[, grep("^raw\\.", colnames(res))][, 1:5]
pol <- res[, c("AGE", "BMI", "MALE", "IPAQ1", "IPAQ2")]
cat(sprintf("\nRaw fits:      max slope difference %.2e, logLik range %.5f\n", max(rng(raw)), diff(range(res[, "raw_logLik"]))))
cat(sprintf("Polished fits: max slope difference %.2e, logLik range %.2e, lambda range %.2e, max |gradient| %.1e\n",
            max(rng(pol)), diff(range(res[, "logLik"])), diff(range(res[, "lam:(Intercept)"])), max(res[, "max_abs_grad"])))
write.csv(res, "results/tau0_loglog_fits.csv", row.names = FALSE)
