# Study B: performance of the adjusted rule and ML by R(delta_E) < 1.6 vs >= 1.6 (all settings).
# The threshold 1.6 is an empirical split for these designs, not a theorem-based threshold.
O <- readRDS("results/simB_adj_reps_polished.rds"); out <- NULL   # estimates polished to |score| < 1e-10 (33_polish_estimates.R)
for (o in O) { M <- o$M; lam <- o$lambda
  ex0 <- M[, "ll0"] > M[, "llE"] + 1e-6; exa <- M[, "lla"] > M[, "llE"] + 1e-6
  e0 <- ifelse(ex0, M[, "l0"], -Inf); er <- ifelse(exa, M[, "la"], e0)
  for (lo in c(TRUE, FALSE)) { s <- if (lo) M[, "R"] < 1.6 else M[, "R"] >= 1.6
    if (!any(s)) next
    out <- rbind(out, data.frame(p = o$p, lambda = lam, n = o$n, Rlt1.6 = lo, N = sum(s), adj_nonex = sum(!exa[s]), ml_nonex = sum(!ex0[s]),
      rmse_ml = sqrt(mean((e0[s] - lam)^2)), rmse_rule = sqrt(mean((er[s] - lam)^2)),
      mdae_ml = median(abs(e0[s] - lam)), mdae_rule = median(abs(er[s] - lam)),
      prof_adj = mean(M[s, "cialo"] <= lam & lam <= M[s, "ciahi"]))) } }
options(width = 200); print(out, digits = 3)
lt <- out[out$Rlt1.6, ]; ge <- out[!out$Rlt1.6, ]
cat("R<1.6: total", sum(lt$N), "adj nonexist", sum(lt$adj_nonex), "; settings rule RMSE < ML:", sum(lt$rmse_rule < lt$rmse_ml), "of", nrow(lt), "\n")
cat("R>=1.6: total", sum(ge$N), "adj nonexist", sum(ge$adj_nonex), "ml nonexist", sum(ge$ml_nonex), "\n")
write.csv(out, "results/simB_domain_R16.csv", row.names = FALSE)
