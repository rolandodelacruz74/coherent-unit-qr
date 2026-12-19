# =====================================================================
# Study C (paper 1): existence of the estimators in each replicate and
# sensitivity of Tables S6 (tab:simC-full) and S7 (tab:simC-het) to the replicates in which
# the UTPN log-log maximum likelihood estimator does not exist.
# Regenerates exactly the replicates of 06_simulation.R (study "B", models
# (1)-(5)) and of 19_studyC_het.R (model (6)), with the same seeds and the
# same parallel streams (mc.cores = 2), and records per replicate:
#  - the RMSE of each method, as in those scripts (reproduction check);
#  - R(delta_E) and the hierarchical classification of Section 5:
#    (i) R < 2: exists (Theorem thm:exist-reg(iii)); (ii) optimizer or
#    profile on LGRID above ell_E + 1e-6: exists; (iii) nonexistence
#    indicated numerically;
#  - the RMSE of the boundary fit, the limit of the UTPN log-log model as
#    lambda -> -infinity: Z = -log Y exponential with mean exp(x' gamma_E),
#    so Q_tau(x) = tau^{exp(x' gamma_E)};
#  - the shape estimates of the separate UTPN logit fits and the convergence
#    codes of the separate logit fits.
# Output: results/studyC_existence_reps.rds, results/studyC_existence.csv
# Usage (from the code folder): Rscript R/35_studyC_existence.R
#        (SUMMARY_ONLY=1 recomputes the summaries from the saved replicates)
# =====================================================================
suppressMessages({library(parallel); library(quantreg)})
options(warn = -1)
source("R/sim_functions.R"); source("R/models.R")
src <- readLines("R/32_hier_existence.R")
eval(parse(text = src[grep("^loga <-", src):(grep("^## interior maximizer", src) - 1)]))   # prof_at, LGRID, grid_check
NC <- 2; PS <- c(0.1, 0.5, 0.9)

## one replicate: methods of Study C plus existence information
one_rep <- function(y, X, Qtrue) {
  z <- -log(y)
  fl <- fit_ll(z, X); e <- exp_fit(z, X)
  fu <- lapply(PS, function(p) fit_qr(y, X, p, "UTPN", hessian = FALSE))
  fk <- lapply(PS, function(p) fit_qr(y, X, p, "KUMAR", hessian = FALSE))
  Qh <- list(
    "UTPN-LL (single)" = sapply(PS, function(p) exp(-exp(drop(X %*% fl$par[1:3])) * cfun(p, fl$par[4]))),
    "UTPN-logit (separate)" = sapply(seq_along(PS), function(j) predict_q(fu[[j]], X, PS[j])),
    "Kumaraswamy (separate)" = sapply(seq_along(PS), function(j) predict_q(fk[[j]], X, PS[j])),
    "Linear QR, logit(y)" = sapply(PS, function(p) plogis(drop(X %*% coef(rq(qlogis(y) ~ X - 1, tau = p))))),
    "Linear QR, loglog(y)" = sapply(PS, function(p) exp(-exp(-drop(X %*% coef(rq(-log(z) ~ X - 1, tau = p)))))),
    "Boundary fit" = sapply(PS, function(p) p^exp(drop(X %*% e$coef))))
  rm <- do.call(rbind, lapply(names(Qh), function(m) data.frame(method = m, p = PS,
          rmse = sqrt(colMeans((Qh[[m]] - Qtrue)^2)))))
  cls <- if (e$R < 2) "exists_R" else if (fl$logLik > e$logLik + 1e-6) "exists_lik" else {
    if (grid_check(z, X, e)$maxgap > 1e-6) "exists_lik" else "nonex_num" }
  list(rmse = rm, info = data.frame(R = e$R, class = cls, lambda_hat = fl$par[4],
       lam_logit_min = min(sapply(fu, function(f) f$par[length(f$par)])),
       conv_utpn_logit = max(sapply(fu, `[[`, "conv")), conv_kum = max(sapply(fk, `[[`, "conv"))))
}
collect <- function(res, lab) {
  rm <- do.call(rbind, lapply(seq_along(res), function(r) cbind(rep = r, res[[r]]$rmse)))
  inf <- do.call(rbind, lapply(seq_along(res), function(r) cbind(rep = r, res[[r]]$info)))
  list(rmse = cbind(lab, rm), info = cbind(lab, inf))
}
OUT <- list(); t0 <- Sys.time()

if (Sys.getenv("SUMMARY_ONLY") != "1") {
## ---------------- models (1)-(5): as 06_simulation.R, study "B" ----------------
RNGkind("L'Ecuyer-CMRG"); set.seed(202); B <- 300
dgps <- c("UTPN-LL", "UTPN-logit", "Kumaraswamy", "Beta", "UTPN-LL contam.")
gen <- function(dgp, x, b) {
  n <- length(x)
  if (dgp %in% c("UTPN-LL", "UTPN-LL contam.")) {
    sig <- exp(-1 + 0.4 * x - 0.3 * b)
    Q <- sapply(PS, function(p) exp(-sig * cfun(p, 0.75)))
    y <- exp(-sig * rtpn(n, 0.75))
    if (dgp == "UTPN-LL contam.") { j <- sample(n, round(0.05 * n)); y[j] <- runif(length(j), 0.001, 0.02) }
  } else if (dgp == "UTPN-logit") {
    mu <- plogis(0.3 + 0.8 * x - 0.5 * b)
    Q <- sapply(PS, function(p) qutpn(p, mu, 0.75, 0.5)); y <- rutpn(n, mu, 0.75, 0.5)
  } else if (dgp == "Kumaraswamy") {
    mu <- plogis(0.3 + 0.8 * x - 0.5 * b)
    Q <- sapply(PS, function(p) qkum(p, mu, 3, 0.5)); y <- qkum(runif(n), mu, 3, 0.5)
  } else {
    mu <- plogis(0.3 + 0.6 * x - 0.4 * b); phi <- 10
    Q <- sapply(PS, function(p) qbeta(p, mu * phi, (1 - mu) * phi)); y <- rbeta(n, mu * phi, (1 - mu) * phi)
  }
  list(y = pmin(pmax(y, 1e-10), 1 - 1e-10), Q = Q)
}
for (dgp in dgps) for (n in c(100, 300)) {
  res <- mclapply(1:B, function(r) {
    x <- rnorm(n); b <- rbinom(n, 1, 0.5); X <- cbind(1, x, b)
    g <- gen(dgp, x, b); one_rep(g$y, X, g$Q)
  }, mc.cores = NC)
  OUT[[length(OUT) + 1]] <- collect(res, data.frame(model = dgp, k = NA, n = n))
  cat(sprintf("%s n=%d done, %.1f min\n", dgp, n, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(OUT, "results/studyC_existence_reps.rds")
}

## ---------------- model (6): as 19_studyC_het.R ----------------
RNGkind("L'Ecuyer-CMRG"); set.seed(919); LAM <- 0.75
gen6 <- function(cc, x, b) {
  n <- length(x); sig <- exp(-1 + 0.4 * x - 0.3 * b); s <- exp(cc * x)
  Q <- sapply(PS, function(p) exp(-sig * cfun(p, LAM)^s))
  y <- exp(-sig * rtpn(n, LAM)^s)
  list(y = pmin(pmax(y, 1e-10), 1 - 1e-10), Q = Q)
}
for (cc in c(0, 0.1, 0.2)) for (n in c(100, 300)) {
  res <- mclapply(1:B, function(r) {
    x <- rnorm(n); b <- rbinom(n, 1, 0.5); X <- cbind(1, x, b)
    g <- gen6(cc, x, b); one_rep(g$y, X, g$Q)
  }, mc.cores = NC)
  OUT[[length(OUT) + 1]] <- collect(res, data.frame(model = "het", k = cc, n = n))
  cat(sprintf("het k=%.1f n=%d done, %.1f min\n", cc, n, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(OUT, "results/studyC_existence_reps.rds")
}

} else OUT <- readRDS("results/studyC_existence_reps.rds")

## ---------------- summaries ----------------
RM <- do.call(rbind, lapply(OUT, `[[`, "rmse")); IN <- do.call(rbind, lapply(OUT, `[[`, "info"))
RM$k[is.na(RM$k)] <- -1; IN$k[is.na(IN$k)] <- -1           # k = -1: models (1)-(5)
key <- function(d) paste(d$model, d$k, d$n, d$rep)
RM$nonex <- IN$class[match(key(RM), key(IN))] == "nonex_num"
ll <- RM$method == "UTPN-LL (single)"
bd <- RM[RM$method == "Boundary fit", ]
RM$rmse_bsub <- RM$rmse
i <- which(ll & RM$nonex)
RM$rmse_bsub[i] <- bd$rmse[match(paste(key(RM[i, ]), RM$p[i]), paste(key(bd), bd$p))]
S <- do.call(rbind, lapply(split(RM[RM$method != "Boundary fit", ], ~ model + k + n + method + p, drop = TRUE), function(d)
  data.frame(d[1, c("model", "k", "n", "method", "p")], reps = nrow(d), nonex = sum(d$nonex),
             rmse_all = 100 * mean(d$rmse), rmse_boundary_sub = 100 * mean(d$rmse_bsub),
             rmse_excl = 100 * mean(d$rmse[!d$nonex]))))
S <- S[order(S$model, S$k, S$n, S$method, S$p), ]
CNT <- aggregate(cbind(R_ge2 = R >= 2, nonex = class == "nonex_num", lam_logit_lt_m20 = lam_logit_min < -20,
                       conv_utpn_logit_ne0 = conv_utpn_logit != 0, conv_kum_ne0 = conv_kum != 0) ~ model + k + n,
                 IN, sum)
print(CNT, row.names = FALSE)
print(S[S$nonex > 0, ], row.names = FALSE, digits = 4)
cat("max |RMSE of stopped UTPN log-log fit - RMSE of boundary fit| over replicates with nonexistence:",
    signif(max(abs(RM$rmse[ll & RM$nonex] - RM$rmse_bsub[ll & RM$nonex])), 3), "\n")
write.csv(S, "results/studyC_existence.csv", row.names = FALSE)
write.csv(CNT, "results/studyC_existence_counts.csv", row.names = FALSE)
cat("total time", as.numeric(difftime(Sys.time(), t0, units = "mins")), "min\n")
