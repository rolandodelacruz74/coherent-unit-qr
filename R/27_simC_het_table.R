# LaTeX rows for Table tab:simC-het (from results/simC_het.csv)
source("R/sim_functions.R")
H <- read.csv("results/simC_het.csv")
ms <- c("UTPN-LL (single)", "UTPN-logit (separate)", "Kumaraswamy (separate)", "Linear QR, logit(y)", "Linear QR, loglog(y)")
for (cc in c(0, .1, .2)) for (n in c(100, 300)) { for (p in c(.1, .5, .9)) {
  v <- round(sapply(ms, function(m) 100 * H$rmse[H$method == m & H$c == cc & H$n == n & abs(H$p - p) < 1e-9]), 2)
  s <- sprintf("%.2f", v); b <- which(v == min(v)); s[b] <- paste0("\\textbf{", s[b], "}")
  sl <- -0.4 - cc * log(cfun(p, 0.75))
  cat(sprintf("%s & %s & %.1f & $%.2f$ & %s \\\\\n", if (p == .1 && n == 100) sprintf("%.1f", cc) else "",
              if (p == .1) n else "", p, sl, paste(s, collapse = " & "))) }
  if (n == 100) cat("\\addlinespace\n") else if (cc < 0.2) cat("\\midrule\n") }
