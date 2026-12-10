# Study A, cell p=1, rho=0, lambda=-1, n=50: profile log-likelihood of the replicate with R = 1.998
suppressMessages(library(parallel)); source("R/sim_functions.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(101)
D <- make_design(50, 1, 0); X <- D$X; del <- true_delta(1, D$kc)
Z <- mclapply(1:500, function(b) exp(drop(X %*% c(-1, del))) * rtpn(50, -1), mc.cores = 2)
O <- readRDS("results/simA_reps.rds"); M <- O[[1]]$M
i <- which(M[, 3] < -50 & M[, "ll"] > M[, "llE"] + 1e-6); z <- Z[[i]]
e <- exp_fit(z, X); cat("check R", e$R, M[i, "R"], "\n")
prof <- function(l) { st <- e$coef; st[1] <- st[1] - log(mom(l)$m1)
  -optim(st, function(g) -ll_fun(c(g, l), z, X), function(g) -gr_fun(c(g, l), z, X)[1:2], method = "BFGS",
         control = list(reltol = 1e-15, maxit = 5000))$value }
g <- c(-200, -150, -100, -80, -60, -50, -40, -36, -30, -25, -20, -15, -10, -5, -2, 0)
print(data.frame(lambda = g, gap = sapply(g, prof) - e$logLik))
o <- optimize(prof, c(-200, -5), maximum = TRUE, tol = 1e-6); print(c(o$maximum, o$objective - e$logLik))
