## Regenerates figures/fig_are.pdf (same code as the I4 block of utpn/R/05_inference.R) and prints Table tab:are.
h   <- function(l) exp(dnorm(l, log = TRUE) - pnorm(l, log.p = TRUE))
mom <- function(l) { hh <- h(l); m1 <- l + hh; m2 <- 1 + l^2 + l * hh; list(m1 = m1, m2 = m2, a = 1 + m2, v = m2 - m1^2) }
cfun  <- function(p, l) l - qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
dlogc <- function(p, l) { q <- qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
                          (1 - exp(log(p) + dnorm(l, log = TRUE) - dnorm(q, log = TRUE))) / cfun(p, l) }
fW   <- function(w, l) dnorm(w - l) / pnorm(l)
fdens_eps <- function(p, l) { cc <- cfun(p, l); fW(cc, l) * cc }
are_slope <- function(p, l) mom(l)$a * p * (1 - p) / fdens_eps(p, l)^2
are_quant <- function(p, l) { M <- mom(l); I2 <- matrix(c(M$a, M$m1, M$m1, M$v), 2)
  g <- c(1, dlogc(p, l)); (p * (1 - p) / fdens_eps(p, l)^2) / drop(t(g) %*% solve(I2) %*% g) }
pg <- c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95); lams <- c(-1, 0.75, 3, 6)
for (f in list(are_slope, are_quant)) print(round(t(sapply(lams, function(l) sapply(pg, f, l = l))), 4))
pdf("results/fig_are.pdf", width = 9, height = 3.6); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
pp <- seq(0.02, 0.98, by = 0.01); cols <- c("black", "steelblue", "darkorange", "forestgreen")
for (ty in 1:2) {
  f <- if (ty == 1) are_slope else are_quant
  M <- sapply(lams, function(l) sapply(pp, f, l = l))
  matplot(pp, M, type = "l", lty = 1, col = cols, log = "y", xlab = expression("quantile level " * tau), ylab = "ARE",
          main = ifelse(ty == 1, "Slopes", "Conditional quantile at the mean covariate"))
  abline(h = 1, lty = 3); legend("top", legend = sapply(lams, function(l) as.expression(bquote(lambda == .(l)))), col = cols, lty = 1, cex = 0.7, bty = "n")
}
invisible(dev.off())
## minimum over tau of the slope ARE for the four lambda values (fine grid)
tt <- seq(0.001, 0.999, by = 0.001)
print(sapply(lams, function(l) { v <- sapply(tt, are_slope, l = l); c(min = min(v), at = tt[which.min(v)]) }))
