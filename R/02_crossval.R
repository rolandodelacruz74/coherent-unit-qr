# =====================================================================
# Validacion cruzada k = 10 repetida (5 veces): perdida pinball,
# cobertura empirica, RMSE (solo como referencia con el paper) y
# log-score predictivo. Compara:
#   * ajustes separados por tau (UTPN, UW, UGHN, KUMAR), como en el paper
#   * UTPN de ajuste unico (tau0 = 0.5) con cuantiles derivados
#   * regresion cuantilica lineal de Koenker sobre logit(y)
# =====================================================================
suppressMessages(library(quantreg))
source("R/models.R")
options(warn = -1)
set.seed(123)
load("data/bodyfat.rda"); d <- bodyfat; y <- d$ARMS
X <- cbind("(Intercept)" = 1, AGE = d$AGE, BMI = d$BMI, MALE = as.numeric(d$SEX == 2),
           IPAQ1 = as.numeric(d$IPAQ == 1), IPAQ2 = as.numeric(d$IPAQ == 2))
TAUS <- c(0.10, 0.25, 0.50, 0.75, 0.90); K <- 10; R <- 5
n <- length(y)
rows <- list()
for (r in 1:R) {
  folds <- sample(rep(1:K, length.out = n))
  for (k in 1:K) {
    tr <- folds != k; te <- !tr
    ## ajuste unico UTPN (tau0 = 0.5)
    fu <- fit_qr(y[tr], X[tr, ], 0.5, "UTPN", hessian = FALSE)
    fp <- fitted_parts(fu, X[te, ])
    ls_single <- sum(dutpn(y[te], fp$mu, fp$lam, 0.5, log = TRUE))
    for (t in TAUS) {
      preds <- list(UTPN_single = predict_q(fu, X[te, ], t))
      for (m in names(MODELS)) {
        f <- fit_qr(y[tr], X[tr, ], t, m, hessian = FALSE)
        preds[[paste0(m, "_sep")]] <- predict_q(f, X[te, ], t)
        if (t == 0.5) {
          fpm <- fitted_parts(f, X[te, ])
          rows[[length(rows) + 1]] <- data.frame(rep = r, fold = k, tau = NA,
            method = paste0(m, "_sep"), metric = "logscore",
            value = sum(MODELS[[m]]$d(y[te], fpm$mu, fpm$lam, 0.5, log = TRUE)))
        }
      }
      qrf <- rq(qlogis(y[tr]) ~ X[tr, ] - 1, tau = t)
      preds[["Koenker_rq_logit"]] <- plogis(drop(X[te, ] %*% coef(qrf)))
      for (nm in names(preds)) {
        q <- preds[[nm]]
        rows[[length(rows) + 1]] <- data.frame(rep = r, fold = k, tau = t, method = nm,
          metric = c("pinball", "coverage", "rmse"),
          value = c(pinball(y[te], q, t), mean(y[te] <= q), sqrt(mean((y[te] - q)^2))))
      }
    }
    rows[[length(rows) + 1]] <- data.frame(rep = r, fold = k, tau = NA, method = "UTPN_single",
                                           metric = "logscore", value = ls_single)
    cat("rep", r, "fold", k, "\n")
  }
}
cv <- do.call(rbind, rows)
write.csv(cv, "results/cv_raw.csv", row.names = FALSE)

agg <- aggregate(value ~ tau + method + metric, data = subset(cv, metric != "logscore"), mean)
agg$value <- round(agg$value, 5)
wide <- reshape(agg, idvar = c("tau", "metric"), timevar = "method", direction = "wide")
names(wide) <- sub("value.", "", names(wide))
wide <- wide[order(wide$metric, wide$tau), ]
write.csv(wide, "results/cv_summary.csv", row.names = FALSE)
cat("\n== Validacion cruzada 10-fold x 5 ==\n"); print(wide, row.names = FALSE)

ls <- aggregate(value ~ method + rep, data = subset(cv, metric == "logscore"), sum)
cat("\n== Log-score predictivo total (promedio sobre repeticiones; mayor es mejor) ==\n")
print(round(tapply(ls$value, ls$method, mean), 2))
