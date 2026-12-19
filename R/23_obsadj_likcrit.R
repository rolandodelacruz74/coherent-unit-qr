# Supplementary Material: Tables S12 (tab:obs-adj) and S16 (tab:profile-ml) with the likelihood criterion for ML and adjusted
# estimators (from 16_recomp_B2B4.R output and 18_studyB_uncond.R output, same data sets).
SCR <- "results/recomp/"; dir.create(SCR, showWarnings = FALSE, recursive = TRUE)
## ML and adjusted estimates, and the Wald (expected/observed information) and profile coverage indicators, are those
## polished to |score| < 1e-10 (33_polish_estimates.R, results/simB_adj_reps_polished.rds); the observed-information
## adjusted estimator (column obs) is the Nelder--Mead output of 16_recomp_B2B4.R.
O <- readRDS("results/simB_adj_reps_polished.rds"); O0 <- readRDS("results/simB_adj_reps.rds"); res <- NULL; jj <- 0
for (o in O) { jj <- jj + 1; if (o$p != 10) next
  f <- sprintf("%sM_%d_%g_%d.rds", SCR, o$p, o$lambda, o$n); if (!file.exists(f)) next
  R <- readRDS(f); M <- o$M; lam <- o$lambda
  chk <- max(abs(R[, "ml"] - O0[[jj]]$M[, "l0"]) + abs(R[, "adj"] - O0[[jj]]$M[, "la"]))   # same data sets as 18
  P <- o$P; lam0 <- o$lambda
  R[, "ml"] <- M[, "l0"]; R[, "adj"] <- M[, "la"]
  R[, "we"] <- abs(M[, "l0"] - lam0) <= 1.96 * P[, "se0"]; R[, "wo"] <- abs(M[, "l0"] - lam0) <= 1.96 * P[, "seo0"]; R[, "pr"] <- P[, "pr0"]
  ex0 <- M[, "ll0"] > M[, "llE"] + 1e-6; exa <- M[, "lla"] > M[, "llE"] + 1e-6
  obsok <- !is.na(R[, "obs"]) & R[, "obs"] >= -20 & R[, "obsok"] == 1
  ok <- ex0 & exa & obsok
  res <- rbind(res, data.frame(lambda = lam, n = o$n, check = chk, retained = sum(ok), obs_div = sum(!obsok),
    obs_div_adjexists = sum(!obsok & exa),
    bias_ml = mean(R[ok, "ml"]) - lam, bias_adj = mean(R[ok, "adj"]) - lam, bias_obs = mean(R[ok, "obs"]) - lam,
    rmse_ml = sqrt(mean((R[ok, "ml"] - lam)^2)), rmse_adj = sqrt(mean((R[ok, "adj"] - lam)^2)),
    rmse_obs = sqrt(mean((R[ok, "obs"] - lam)^2)),
    ml_exist = sum(ex0), we = mean(R[ex0, "we"]), wo = mean(R[ex0, "wo"]), pr = mean(R[ex0, "pr"])))
}
print(res, digits = 3); write.csv(res, "results/obsadj_likcrit.csv", row.names = FALSE)
