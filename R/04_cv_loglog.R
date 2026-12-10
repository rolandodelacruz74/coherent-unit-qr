# CV adicional: UTPN de ajuste unico con enlace log-log vs logit (mismas semillas que 02)
suppressMessages(library(quantreg)); source("R/models.R"); options(warn = -1); set.seed(123)
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS; n <- length(y)
X <- cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))
TAUS <- c(0.10, 0.25, 0.50, 0.75, 0.90); out <- NULL
for (r in 1:5) { folds <- sample(rep(1:10, length.out = n))
  for (k in 1:10) { tr <- folds != k; te <- !tr
    for (lk in c("logit", "loglog")) {
      f <- fit_qr(y[tr], X[tr, ], 0.5, "UTPN", link = lk, hessian = FALSE)
      fp <- fitted_parts(f, X[te, ])
      out <- rbind(out, data.frame(link = lk, tau = NA, metric = "logscore",
                   value = sum(dutpn(y[te], fp$mu, fp$lam, 0.5, log = TRUE)) / 5))
      for (t in TAUS) { q <- predict_q(f, X[te, ], t)
        out <- rbind(out, data.frame(link = lk, tau = t, metric = c("pinball", "coverage"),
                                     value = c(pinball(y[te], q, t), mean(y[te] <= q)))) } } } }
agg <- aggregate(value ~ tau + metric + link, subset(out, metric != "logscore"), mean)
print(reshape(agg, idvar = c("tau", "metric"), timevar = "link", direction = "wide"), row.names = FALSE)
print(round(tapply(out$value[out$metric == "logscore"], out$link[out$metric == "logscore"], sum), 2))
