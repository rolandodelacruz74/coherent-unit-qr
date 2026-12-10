# LaTeX rows for Study B tables (unconditional: tab:adjusted; conditional: tab:adjusted-cond)
U <- read.csv("results/simB_uncond.csv"); C <- read.csv("results/simB_cond_likcrit.csv")
f <- function(x) { if (is.infinite(x)) return(if (x < 0) "$-\\infty$" else "$\\infty$")
  s <- sprintf("%.2f", x); if (s == "-0.00") s <- "0.00"; if (substr(s, 1, 1) == "-") paste0("$", s, "$") else s }
lamf <- function(l) if (l == -1) "$-1$" else if (l == 0.75) "$0.75$" else "$3$"
cat("% unconditional\n")
for (i in seq_len(nrow(U))) { r <- U[i, ]
  if (i == 10) cat("\\addlinespace\n")
  cat(sprintf("%d & %s & %d & %d/%d & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n", r$p, lamf(r$lambda), r$n,
    r$ml_bnd, r$adj_nonex, f(r$bias_ml), f(r$bias_rule), f(r$med_ml), f(r$med_rule), f(r$rmse_ml), f(r$rmse_rule),
    f(r$mdae_ml), f(r$mdae_rule), f(r$wald_ml), f(r$wald_rule), f(r$prof_ml), f(r$prof_adj))) }
cat("% conditional\n")
for (i in seq_len(nrow(C))) { r <- C[i, ]
  if (i == 10) cat("\\addlinespace\n")
  cat(sprintf("%d & %s & %d & %d & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n", r$p, lamf(r$lambda), r$n, r$valid,
    f(r$bias_ml), f(r$bias_adj), f(r$med_ml), f(r$med_adj), f(r$rmse_ml), f(r$rmse_adj), f(r$wald_ml), f(r$wald_adj), f(r$prof_adj))) }
cat("left-unbounded profile l_A at lambda=-1:", round(U$profadj_leftunb[U$lambda == -1], 2), "\n")
