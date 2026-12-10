# Figuras y tablas resumen de la simulacion (paper 1)
A <- read.csv("results/simA.csv")
cols <- c("black", "steelblue", "darkorange"); lams <- c(-1, 0.75, 3)
pdf("results/fig_simA.pdf", width = 10, height = 6.5)
par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), oma = c(0, 0, 0, 0))
for (pp in c(1, 5, 10)) {
  S <- A[A$p == pp & A$rho == 0, ]
  plot(NA, xlim = c(50, 500), ylim = c(0.75, 1), log = "x", xlab = "n", ylab = "Coverage (slopes)",
       main = paste0("p = ", pp, if (pp > 1) ", rho = 0" else ""))
  abline(h = 0.95, lty = 3)
  for (j in 1:3) { s <- S[S$lambda == lams[j], ]; lines(s$n, s$slope_cov, type = "b", col = cols[j], pch = 16) }
  if (pp == 1) legend("bottomright", legend = sapply(lams, function(l) as.expression(bquote(lambda == .(l)))),
                      col = cols, lty = 1, pch = 16, bty = "n")
}
for (pp in c(1, 5, 10)) {
  S <- A[A$p == pp & A$rho == 0, ]
  plot(NA, xlim = c(50, 500), ylim = c(0.3, 1), log = "x", xlab = "n", ylab = expression("Coverage (" * lambda * ")"),
       main = paste0("p = ", pp, if (pp > 1) ", rho = 0" else ""))
  abline(h = 0.95, lty = 3)
  for (j in 1:3) { s <- S[S$lambda == lams[j], ]; lines(s$n, s$lam_cov, type = "b", col = cols[j], pch = 16) }
}
dev.off()

## Tabla compacta para el texto (rho = 0 y rho = 0.8)
T <- A[A$rho %in% c(0, 0.8), c("p", "rho", "lambda", "n", "nonexist", "agree_thm3", "slope_rmse",
                              "slope_rmse_asym", "slope_cov", "lam_bias", "lam_medbias", "lam_rmse", "lam_cov")]
T <- T[order(T$lambda, T$p, T$rho, T$n), ]
write.csv(T, "results/simA_table.csv", row.names = FALSE)
