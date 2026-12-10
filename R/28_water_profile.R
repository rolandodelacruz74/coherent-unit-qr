suppressMessages({}); options(warn=-1)
source("R/models.R"); source("R/sim_functions.R")
load("data/water.rda"); water <- as.data.frame(water)
yw <- water$phpws; zw <- -log(yw)
Xw <- cbind(1, scale(data.frame(mhdi = water$mhdi, region = water$region, lpop = log(water$pop))))
ge <- glm.fit(Xw, zw, family = Gamma(link = "log")); muE <- ge$fitted.values
llE <- sum(dexp(zw, 1 / muE, log = TRUE)) + sum(zw)
g0 <- coef(lm(log(zw) ~ Xw - 1))
prof1 <- function(l, starts=list(g0)) {
  best <- -Inf
  for (s in starts) { st <- s; st[1] <- s[1] + log(mean(zw * exp(-drop(Xw %*% s)))) - log(mom(l)$m1)
    o <- optim(st, function(g) -ll_fun(c(g, l), zw, Xw), function(g) -gr_fun(c(g, l), zw, Xw)[1:4],
             method = "BFGS", control = list(maxit = 10000, reltol = 1e-15))
    best <- max(best, -o$value + sum(zw)) }
  best }
gE <- log(muE); gEc <- coef(lm(gE ~ Xw - 1))
lg <- c(seq(3, -30, by = -0.25), seq(-31, -100, by = -1), seq(-110, -500, by = -10))
pr <- sapply(lg, function(l) prof1(l, list(g0, gEc)))
gap <- pr - llE
cat("llE", llE, " n grid", length(lg), " max gap", max(gap), " at lambda", lg[which.max(gap)], "\n")
cat("any gap>0:", any(gap > 0), "\n")
print(round(cbind(lambda=lg, gap=gap)[lg %in% c(3,2,0,-2,-5,-10,-20,-30,-50,-100,-200,-300,-500),],4))
cat("monotone increasing in -lambda over lambda<=0:", all(diff(gap[lg<=0]) >= -1e-6), "\n")
# full ML from many starts
ff <- fit_ll(zw, Xw, starts = c(-30,-15,-8,-5,-2,0,2,6))
print(ff[c("par","value")][1:2])
