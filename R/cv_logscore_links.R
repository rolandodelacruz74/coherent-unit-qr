suppressMessages(library(quantreg)); source("R/models.R"); options(warn = -1)
set.seed(123)
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS
X <- cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))
K <- 10; R <- 5; n <- length(y); out <- NULL
for (r in 1:R) { folds <- sample(rep(1:K, length.out = n))
  for (k in 1:K) { tr <- folds != k; te <- !tr
    for (m in names(MODELS)) for (lk in c("logit", "loglog")) {
      f <- fit_qr(y[tr], X[tr, ], 0.5, m, link = lk, hessian = FALSE); fp <- fitted_parts(f, X[te, ])
      out <- rbind(out, data.frame(r = r, m = m, lk = lk, v = sum(MODELS[[m]]$d(y[te], fp$mu, fp$lam, 0.5, log = TRUE))))
    } } }
a <- aggregate(v ~ m + lk + r, out, sum); print(round(tapply(a$v, list(a$m, a$lk), mean), 2))
