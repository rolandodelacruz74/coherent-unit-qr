# =====================================================================
# Enlace coherente de cada modelo de la Tabla 1 (parametrizacion publicada).
# Por la Proposicion de familias de localizacion transformadas, un modelo es
# una familia de T-localizacion sii T(Q_p) - T(mu) no depende de mu (mu = cuantil
# tau0) para todo p; entonces T es (salvo transformaciones afines) su unico
# enlace coherente sobre R. Se evalua el rango max_mu - min_mu de esa diferencia
# para T en {logit, probit, cloglog, loglog}.
# =====================================================================
.libPaths(c("~/Rlib", .libPaths()))
src <- readLines("R/13_class_membership.R")
cut1 <- grep("^P <- c\\(0.05", src)[1]; cut2 <- grep("^res2 <- do.call", src)[1]
eval(parse(text = src[1:(cut1 - 1)]))                         # definiciones y cands
eval(parse(text = src[grep("^qull <-", src):(grep("^cands2 <-", src) - 1)]))
cands$"Unit log-log" <- list(q = qull, th = c(0.5, 1, 2, 5))
cands$"Unit Burr-Hatke" <- list(q = qubh, th = 1)
links <- list(logit = qlogis, probit = qnorm,
              cloglog = function(y) log(-log(1 - y)), loglog = function(y) -log(-log(y)))
P <- c(0.05, 0.1, 0.25, 0.75, 0.9, 0.95); MU <- c(0.05, 0.2, 0.5, 0.8, 0.95); TAU <- c(0.25, 0.5, 0.75)
res <- do.call(rbind, lapply(names(cands), function(nm) {
  cd <- cands[[nm]]
  dev <- sapply(links, function(g) { d <- 0
    for (th in cd$th) for (tau in TAU) for (p in P) {
      v <- sapply(MU, function(mu) g(cd$q(p, mu, th, tau)) - g(mu)); v <- v[is.finite(v)]
      if (length(v) >= 2) d <- max(d, max(v) - min(v)) }
    d })
  data.frame(model = nm, t(signif(dev, 3)),
             coherent_link = if (any(dev < 1e-8)) paste(names(links)[dev < 1e-8], collapse = ",") else "none of the four")
}))
print(res, row.names = FALSE)
write.csv(res, "results/coherent_links.csv", row.names = FALSE)
## Unit NET: el modelo publicado liga log(lambda) con (beta, alpha) fijos; se usa el
## cuantil tau del parametro ligado en lugar de mu (como en 13_class_membership.R)
eval(parse(text = src[grep("^FNET <-", src):grep("^qNET <-", src)]))
devN <- sapply(links, function(g) { d <- 0
  for (b in c(0.5, 1, 2)) for (a in c(-0.5, 0.5)) for (tau in TAU) for (p in P) {
    v <- sapply(c(0.2, 0.5, 1, 2, 5), function(l) g(exp(-qNET(1 - p, l, b, a))) - g(exp(-qNET(1 - tau, l, b, a))))
    d <- max(d, diff(range(v))) }
  d })
res <- rbind(res, data.frame(model = "Unit NET", t(signif(devN, 3)),
  coherent_link = if (any(devN < 1e-8)) names(links)[devN < 1e-8] else "none of the four"))
print(res[nrow(res), ], row.names = FALSE)
write.csv(res, "results/coherent_links.csv", row.names = FALSE)
