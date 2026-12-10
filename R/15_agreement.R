# =====================================================================
# Concordancia entre la existencia del MLE y el criterio R(delta_E) < 2
# (Teorema 3 y Conjetura 1), con el diseno del estudio A.
# - delta_E se obtiene maximizando directamente la verosimilitud concava
#   de la regresion exponencial (exp_fit), no con glm.fit.
# - Existencia del MLE: el ajuste UTPN supera estrictamente a la frontera,
#   l(ajuste) > l_E + 1e-6 (caracterizacion del Teorema 3(ii)-(iv)).
# =====================================================================
suppressMessages(library(parallel)); options(warn = -1)
source("R/sim_functions.R")
RNGkind("L'Ecuyer-CMRG"); set.seed(515)
cells <- rbind(expand.grid(p = 1, rho = 0, lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)),
               expand.grid(p = c(5, 10), rho = c(0, 0.5, 0.8), lambda = c(-1, 0.75, 3), n = c(50, 100, 200, 500)))
B <- 500; out <- NULL
for (k in seq_len(nrow(cells))) {
  cl <- cells[k, ]; D <- make_design(cl$n, cl$p, cl$rho); X <- D$X; del <- true_delta(cl$p, D$kc)
  r <- mclapply(1:B, function(b) tryCatch({
    z <- exp(drop(X %*% c(-1, del))) * rtpn(cl$n, cl$lambda)
    e <- exp_fit(z, X); f <- fit_ll(z, X)
    c(exists = f$logLik > e$logLik + 1e-6, crit = e$R < 2, gap = f$logLik - e$logLik, lh = f$par[ncol(X) + 1])
  }, error = function(e) rep(NA, 4)), mc.cores = 2)
  M <- do.call(rbind, r); M <- M[!is.na(M[, 1]), , drop = FALSE]
  disc <- M[, 1] != M[, 2]
  out <- rbind(out, data.frame(cl, valid = nrow(M), nonexist = mean(M[, 1] == 0), crit_ge2 = mean(M[, 2] == 0),
                               agree = mean(!disc), n_disc = sum(disc),
                               disc_detail = if (any(disc)) paste(sprintf("exists=%d,crit=%d,gap=%.2g,lam=%.1f",
                                 M[disc, 1], M[disc, 2], M[disc, 3], M[disc, 4]), collapse = " | ") else ""))
  cat(sprintf("[%2d/84] p=%2d rho=%.1f lambda=%5.2f n=%3d nonexist=%.3f agree=%.4f n_disc=%d\n", k, cl$p, cl$rho,
              cl$lambda, cl$n, mean(M[, 1] == 0), mean(!disc), sum(disc)))
  write.csv(out, "results/agreement_thm3.csv", row.names = FALSE)
}
