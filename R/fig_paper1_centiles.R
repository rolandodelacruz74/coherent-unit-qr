## Figures 1 and 2 of paper 1 (body fat and stem cell centiles), revised for legibility.
## Body fat: UTPN log-log model (fit and delta bands as in 05_inference.R, section I6).
## Stem cells: unit-Weibull log-log model (as in apps_extra.R).
## Run from the repository root: Rscript R/fig_paper1_centiles.R [output_dir]
suppressMessages({library(numDeriv); library(survival)}); options(warn = -1)
args <- commandArgs(trailingOnly = TRUE); out <- if (length(args)) args[1] else "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

source("R/sim_functions.R"); source("R/polish_functions.R")
cfun  <- function(p, l) l - qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
dlogc <- function(p, l) { q <- qnorm(log(p) + pnorm(l, log.p = TRUE), log.p = TRUE)
                          (1 - exp(log(p) + dnorm(l, log = TRUE) - dnorm(q, log = TRUE))) / cfun(p, l) }
fit_ll <- function(z, X, starts = c(-2, 0, 2, 6)) {
  g0 <- coef(lm(log(z) ~ X - 1)); best <- NULL
  for (l0 in starts) {
    st <- c(g0, l0); st[1] <- g0[1] + log(mean(z * exp(-drop(X %*% g0)))) - log(mom(l0)$m1)
    o <- try(optim(st, function(t) -ll_fun(t, z, X), function(t) -gr_fun(t, z, X),
                   method = "BFGS", control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  list(par = best$par, logLik = -best$value)
}
qdelta_ll <- function(par, V, x, p) {
  k <- length(x); zeta <- sum(x * par[1:k]) + log(cfun(p, par[k + 1]))
  g <- c(x, dlogc(p, par[k + 1])); se <- sqrt(drop(t(g) %*% V %*% g))
  c(est = exp(-exp(zeta)), lo = exp(-exp(zeta + 1.96 * se)), hi = exp(-exp(zeta - 1.96 * se)))
}

## place labels at the right end of the curves, spreading them so that they do not overlap
spread <- function(y, gap) {
  o <- order(y); ys <- y[o]
  for (i in seq_along(ys)[-1]) ys[i] <- max(ys[i], ys[i - 1] + gap)
  ys <- ys - (mean(ys) - mean(y[o]))                      # recentre the block
  for (i in rev(seq_along(ys))[-1]) ys[i] <- min(ys[i], ys[i + 1] - gap)
  out <- numeric(length(y)); out[o] <- ys; out
}
label_curves <- function(xend, yend, labs, ylim, cex = 0.8) {
  yl <- spread(yend, 0.045 * diff(ylim)); dx <- 0.012 * diff(par("usr")[1:2])
  segments(xend, yend, xend + dx, yl, col = "grey40", lwd = 0.6, xpd = TRUE)
  text(xend + dx, yl, labs, pos = 4, offset = 0.2, cex = cex, xpd = TRUE)
}
band_col <- adjustcolor("steelblue", 0.25); pt_col <- adjustcolor("grey55", 0.55)

## ---------------- Figure 1: body fat ----------------
load("data/bodyfat.rda"); d <- bodyfat; z <- -log(d$ARMS)
Xb <- cbind(1, AGEc = (d$AGE - mean(d$AGE)) / 10, BMIc = d$BMI - mean(d$BMI),
            MALE = d$SEX == 2, IPAQ1 = d$IPAQ == 1, IPAQ2 = d$IPAQ == 2) * 1
Xb[, 4:6] <- sweep(Xb[, 4:6], 2, colMeans(Xb[, 4:6]))
fb <- fit_ll(z, Xb); Vb <- info_inv(Xb, fb$par[7])
cat("body fat UTPN log-log: logLik (y scale)", round(fb$logLik + sum(z), 3), " lambda", round(fb$par[7], 3), "\n")
mk <- function(age, bmi, male) { x <- c(1, (age - mean(d$AGE)) / 10, bmi - mean(d$BMI), male, 0, 0)
  x[4:6] <- x[4:6] - colMeans((cbind(d$SEX == 2, d$IPAQ == 1, d$IPAQ == 2)) * 1); x }
bmi <- seq(18.5, 29.9, length.out = 60); cent <- c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95); ylim1 <- c(0, 0.6)
pdf(file.path(out, "fig_centiles_loglog.pdf"), width = 10, height = 4.8)
par(mfrow = c(1, 2), mar = c(4, 4, 3.2, 3.2), mgp = c(2.4, 0.8, 0))
for (male in 0:1) {
  sel <- (d$SEX == 2) == male
  plot(d$BMI[sel], d$ARMS[sel], col = pt_col, pch = 16, cex = 0.55, ylim = ylim1, xlim = range(bmi),
       xlab = "Body mass index", ylab = "Proportion of fat in the arms", main = "")
  title(main = ifelse(male == 1, "Men", "Women"), line = 1.9, cex.main = 1.05)
  mtext("Curves: aged 46, sedentary; points: all ages and activity levels", side = 3, line = 0.6, cex = 0.72)
  ends <- numeric(0)
  for (p in cent) {
    Q <- t(sapply(bmi, function(b) qdelta_ll(fb$par, Vb, mk(46, b, male), p)))
    if (p %in% c(0.1, 0.9)) polygon(c(bmi, rev(bmi)), c(Q[, "lo"], rev(Q[, "hi"])), col = band_col, border = NA)
    lines(bmi, Q[, "est"], lwd = ifelse(p == 0.5, 2, 1)); ends <- c(ends, tail(Q[, "est"], 1))
  }
  label_curves(max(bmi), ends, formatC(cent, format = "f", digits = 2), ylim1)
}
dev.off()

## ---------------- Figure 2: stem cells ----------------
source("R/models.R")
load("data/sdac.rda"); y <- sdac$rcd
Xraw <- data.frame(age = sdac$age, male = (sdac$gender == "M") * 1, chemo = sdac$chemo)
ctr <- colMeans(Xraw); scl <- c(age = 10, male = 1, chemo = 1)
Xs <- sweep(sweep(as.matrix(Xraw), 2, ctr), 2, scl, "/"); X <- cbind("(Intercept)" = 1, Xs); k <- ncol(X)
fUW <- fit_qr(y, X, .5, "UW", "loglog", hessian = TRUE)
cat("stem cells UW log-log: logLik", round(fUW$logLik, 3), "\n")
qfun <- function(th, x, pp) { mu <- exp(-exp(-sum(x * th[1:k]))); quw(pp, mu, exp(th[k + 1]), .5) }
zf <- function(th, x, pp) log(-log(qfun(th, x, pp)))
ages <- seq(min(sdac$age), max(sdac$age), length.out = 60); cent2 <- c(0.1, 0.25, 0.5, 0.75, 0.9); ylim2 <- c(0.2, 1)
pdf(file.path(out, "fig_sdac_centiles.pdf"), width = 10, height = 4.8)
par(mfrow = c(1, 2), mar = c(4, 4, 3.2, 3.2), mgp = c(2.4, 0.8, 0))
for (ch in 0:1) {
  sel <- sdac$chemo == ch
  plot(sdac$age[sel], y[sel], pch = 16, cex = 0.55, col = pt_col, ylim = ylim2, xlim = range(ages),
       xlab = "Age (years)", ylab = "Recovery rate of viable CD34+ cells", main = "")
  title(main = ifelse(ch == 0, "One-day protocol", "Three-day protocol"), line = 1.9, cex.main = 1.05)
  mtext("Curves: men; points: all patients (men and women)", side = 3, line = 0.6, cex = 0.72)
  ends <- numeric(0)
  for (pp in cent2) {
    Q <- t(sapply(ages, function(a) { x <- (c(1, a, 1, ch) - c(0, ctr)) / c(1, scl)
      ze <- zf(fUW$par, x, pp); g <- grad(function(t) zf(t, x, pp), fUW$par); se <- sqrt(drop(t(g) %*% fUW$vcov %*% g))
      c(exp(-exp(ze)), exp(-exp(ze + 1.96 * se)), exp(-exp(ze - 1.96 * se))) }))
    if (pp %in% c(0.1, 0.9)) polygon(c(ages, rev(ages)), c(Q[, 2], rev(Q[, 3])), col = band_col, border = NA)
    lines(ages, Q[, 1], lwd = ifelse(pp == .5, 2, 1)); ends <- c(ends, tail(Q[, 1], 1))
  }
  label_curves(max(ages), ends, formatC(cent2, format = "f", digits = 2), ylim2)
}
dev.off()
cat("figures written to", out, "\n")
