# =====================================================================
# Summaries of Study B from results/simB_adj_reps.rds (18_studyB_uncond.R)
# Existence: likelihood criterion (sup > ell_E + 1e-6). For the ML estimator this coincides with the
#  hierarchical classification of 32_hier_existence.R (every replicate with R(delta_E) < 2 passes the
#  likelihood comparison; the 5 with R >= 2 are not certified by the profile grid). For the adjusted
#  estimator the classification is numerical (no analogue of Theorem thm:exist-reg(iii)); the profile
#  grid of ell_A confirms all 153 nonexistence indications (results/hier_existence_B.csv).
# "Rule" below is a reporting procedure, not the adjusted (Cox-Reid) estimator itself; the adjusted
#  estimator alone is summarized conditionally on existence (results/simB_cond_likcrit.csv).
# Declared rule for unconditional summaries (all 300 replicates):
#  - ML: lambda-hat if the ML estimator exists, otherwise the boundary fit
#    (lambda = -Inf).
#  - Adjusted procedure ("Adj. rule"): adjusted estimate if it exists,
#    otherwise the ML estimate if it exists, otherwise the boundary fit.
#  - Wald intervals: those of the estimate reported; a boundary fit gives no
#    Wald interval and counts as non-covering.
#  - Profile intervals of ell and of ell_A: {lambda: 2(sup - prof(lambda)) <=
#    chi2_1(0.95)}, sup = max(attained value, ell_E); unbounded to the left
#    when 2(sup - ell_E) <= chi2_1(0.95). Computed in every replicate.
#  - Mean bias and RMSE are infinite when a boundary fit occurs; median bias
#    and the median absolute error (MdAE) are always reported.
# =====================================================================
O <- readRDS("results/simB_adj_reps_polished.rds")   # estimates polished to |score| < 1e-10 (33_polish_estimates.R)
old <- read.csv("results/adjusted_likelihood_ml.csv")
SCR <- "/tmp/claude-0/-home-claude/8456072c-69cc-540a-aaf8-d0ef50e021d4/scratchpad/"
tol <- 1e-6; rows <- list(); cond <- list(); sens <- list(); dom <- list()
for (o in O) {
  M <- o$M; lam <- o$lambda; M <- M[!is.na(M[, "l0"]), , drop = FALSE]; N <- nrow(M)
  ## reproduction check against 09b (same data sets)
  f <- sprintf("%sadjM_%d_%g_%d.rds", SCR, o$p, lam, o$n)
  rep_ok <- if (file.exists(f)) { A <- readRDS(f); max(abs(A[, 1] - M[, "l0"]) + abs(A[, 2] - M[, "la"])) } else NA
  ex0 <- M[, "ll0"] > M[, "llE"] + tol; exa <- M[, "lla"] > M[, "llE"] + tol
  old0 <- M[, "l0"] < -20; olda <- M[, "la"] < -20
  sens[[length(sens) + 1]] <- data.frame(p = o$p, lambda = lam, n = o$n, repro_maxdiff = rep_ok,
    ml_nonex_lik = sum(!ex0), ml_nonex_old = sum(old0), adj_nonex_lik = sum(!exa), adj_nonex_old = sum(olda),
    ml_b20 = sum(!(M[, "b0_20"] > M[, "llE"] + tol)), ml_b60 = sum(!(M[, "b0_60"] > M[, "llE"] + tol)),
    adj_b20 = sum(!(M[, "ba_20"] > M[, "llE"] + tol)), adj_b60 = sum(!(M[, "ba_60"] > M[, "llE"] + tol)),
    min_la_exist = min(M[exa, "la"]), max_la_nonex = if (any(!exa)) max(M[!exa, "la"]) else NA,
    min_l0_exist = min(M[ex0, "l0"]))
  ## unconditional
  est0 <- ifelse(ex0, M[, "l0"], -Inf)
  estr <- ifelse(exa, M[, "la"], ifelse(ex0, M[, "l0"], -Inf))
  ser <- ifelse(exa, M[, "sea"], ifelse(ex0, M[, "se0"], NA))
  w0 <- ifelse(ex0, abs(M[, "l0"] - lam) <= 1.96 * M[, "se0"], FALSE)
  wr <- ifelse(is.na(ser), FALSE, abs(estr - lam) <= 1.96 * ser)
  p0 <- M[, "ci0lo"] <= lam & lam <= M[, "ci0hi"]; pa <- M[, "cialo"] <= lam & lam <= M[, "ciahi"]
  rows[[length(rows) + 1]] <- data.frame(p = o$p, lambda = lam, n = o$n, N = N,
    ml_bnd = sum(!ex0), adj_nonex = sum(!exa),
    bias_ml = mean(est0) - lam, bias_rule = mean(estr) - lam,
    med_ml = median(est0) - lam, med_rule = median(estr) - lam,
    rmse_ml = sqrt(mean((est0 - lam)^2)), rmse_rule = sqrt(mean((estr - lam)^2)),
    mdae_ml = median(abs(est0 - lam)), mdae_rule = median(abs(estr - lam)),
    wald_ml = mean(w0), wald_rule = mean(wr), prof_ml = mean(p0), prof_adj = mean(pa),
    profadj_leftunb = mean(is.infinite(M[, "cialo"])), profml_leftunb = mean(is.infinite(M[, "ci0lo"])))
  ## conditional on existence of both (as in the old table, new criterion)
  ok <- ex0 & exa
  wa <- abs(M[ok, "la"] - lam) <= 1.96 * M[ok, "sea"]
  cond[[length(cond) + 1]] <- data.frame(p = o$p, lambda = lam, n = o$n, valid = sum(ok),
    bias_ml = mean(M[ok, "l0"]) - lam, bias_adj = mean(M[ok, "la"]) - lam,
    med_ml = median(M[ok, "l0"]) - lam, med_adj = median(M[ok, "la"]) - lam,
    rmse_ml = sqrt(mean((M[ok, "l0"] - lam)^2)), rmse_adj = sqrt(mean((M[ok, "la"] - lam)^2)),
    wald_ml = mean(w0[ok]), wald_adj = mean(wa), prof_adj = mean(pa[ok]))
  ## domain: by R(delta_E)
  for (rc in c(1.6, 1.7, 1.8)) {
    s <- M[, "R"] < rc
    dom[[length(dom) + 1]] <- data.frame(p = o$p, lambda = lam, n = o$n, Rcut = rc, n_below = sum(s),
      adj_nonex_below = sum(!exa & s), adj_nonex_above = sum(!exa & !s),
      mdae_ml_below = median(abs(est0[s] - lam)), mdae_rule_below = median(abs(estr[s] - lam)),
      rmse_ml_below = sqrt(mean((est0[s] - lam)^2)), rmse_rule_below = sqrt(mean((estr[s] - lam)^2)),
      prof_adj_below = mean(pa[s]), prof_ml_below = mean(p0[s]))
  }
}
U <- do.call(rbind, rows); C <- do.call(rbind, cond); S <- do.call(rbind, sens); Dm <- do.call(rbind, dom)
write.csv(U, "results/simB_uncond.csv", row.names = FALSE)
write.csv(C, "results/simB_cond_likcrit.csv", row.names = FALSE)
write.csv(S, "results/simB_classification.csv", row.names = FALSE)
write.csv(Dm, "results/simB_domain.csv", row.names = FALSE)
options(width = 200)
print(S); print(U, digits = 3); print(C, digits = 3); print(Dm[Dm$lambda == -1 | Dm$Rcut == 1.7, ], digits = 3)
## R(delta_E) distribution by setting
print(do.call(rbind, lapply(O, function(o) data.frame(p = o$p, lambda = o$lambda, n = o$n,
  t(round(quantile(o$M[, "R"], c(.05, .25, .5, .75, .95), na.rm = TRUE), 3))))))
