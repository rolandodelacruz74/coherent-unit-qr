# Figure fig:simA from results/simA_final.csv (hierarchical existence classification, 21_studyA_tables.R)
A <- read.csv("results/simA_final.csv")
cols <- c("black", "steelblue", "darkorange"); lams <- c(-1, 0.75, 3)
ttl <- function(pp) if (pp > 1) bquote(p == .(pp) * "," ~~ rho == 0) else bquote(p == .(pp))
pdf("results/fig_simA.pdf", width = 10, height = 6.5)
par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1))
for (pp in c(1, 5, 10)) { S <- A[A$p == pp & A$rho == 0, ]
  plot(NA, xlim = c(50, 500), ylim = c(0.75, 1), log = "x", xlab = "n", ylab = "Coverage (slopes)", main = ttl(pp))
  abline(h = 0.95, lty = 3)
  for (j in 1:3) { s <- S[S$lambda == lams[j], ]; lines(s$n, s$slope_cov, type = "b", col = cols[j], pch = 16) }
  if (pp == 1) legend("bottomright", legend = sapply(lams, function(l) as.expression(bquote(lambda == .(l)))),
                      col = cols, lty = 1, pch = 16, bty = "n") }
for (pp in c(1, 5, 10)) { S <- A[A$p == pp & A$rho == 0, ]
  plot(NA, xlim = c(50, 500), ylim = c(0.3, 1), log = "x", xlab = "n", ylab = expression("Coverage (" * lambda * ")"), main = ttl(pp))
  abline(h = 0.95, lty = 3)
  for (j in 1:3) { s <- S[S$lambda == lams[j], ]; lines(s$n, s$lam_cov, type = "b", col = cols[j], pch = 16) } }
dev.off()
