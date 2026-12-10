# =====================================================================
# Study C, model (5) (UTPN log-log with 5% contamination near zero):
# distribution of R(delta_E) = mean(w^2)/mean(w)^2, w = z / fitted values of
# the boundary model (exponential regression for z = -log y), in 300
# additional data sets for each n in {100, 300}. Data are generated as in
# 06_simulation.R (study "B", dgp "UTPN-LL contam.").
# Usage (from the repository root): Rscript R/29_contam_R.R
# =====================================================================
source("R/sim_functions.R"); options(warn = -1)
RNGkind("L'Ecuyer-CMRG"); set.seed(2929)
B <- 300; out <- NULL
for (n in c(100, 300)) {
  res <- t(replicate(B, {
    x <- rnorm(n); b <- rbinom(n, 1, 0.5); X <- cbind(1, x, b)
    y <- exp(-exp(-1 + 0.4 * x - 0.3 * b) * rtpn(n, 0.75))
    j <- sample(n, round(0.05 * n)); y[j] <- runif(length(j), 0.001, 0.02)
    y <- pmin(pmax(y, 1e-10), 1 - 1e-10)
    e <- exp_fit(-log(y), X); c(R = e$R, grad = e$grad)
  }))
  out <- rbind(out, data.frame(n = n, rep = 1:B, R = res[, "R"], grad = res[, "grad"]))
  cat(sprintf("n = %3d: R(delta_E) > 2 in %d of %d; R >= 2 in %d; min R = %.3f, median R = %.3f, max R = %.3f; max |gradient| = %.1e\n",
              n, sum(res[, "R"] > 2), B, sum(res[, "R"] >= 2), min(res[, "R"]), median(res[, "R"]),
              max(res[, "R"]), max(res[, "grad"])))
}
write.csv(out, "results/contam_R.csv", row.names = FALSE)
