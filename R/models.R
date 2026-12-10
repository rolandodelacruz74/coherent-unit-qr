# =====================================================================
# Modelos de regresion cuantilica parametrica para datos en (0,1)
# UTPN (propuesto), UW, UGHN y Kumaraswamy (competidores)
# Cada modelo se define por: logpdf, cdf y funcion cuantil, todos
# parametrizados por (mu = cuantil tau, lambda = forma, tau conocido).
# =====================================================================

## ---------- UTPN ----------------------------------------------------
## a(tau, lambda) = Phi^{-1}(tau * Phi(lambda)) - lambda  (< 0)
a_utpn <- function(tau, lambda) {
  qnorm(log(tau) + pnorm(lambda, log.p = TRUE), log.p = TRUE) - lambda
}

## s = a / log(mu) > 0  (inverso de sigma)
dutpn <- function(y, mu, lambda, tau, log = FALSE) {
  s  <- a_utpn(tau, lambda) / log(mu)
  lf <- -pnorm(lambda, log.p = TRUE) + log(s) - log(y) +
        dnorm(s * log(y) + lambda, log = TRUE)
  if (log) lf else exp(lf)
}
putpn <- function(y, mu, lambda, tau) {
  s <- a_utpn(tau, lambda) / log(mu)
  exp(pnorm(s * log(y) + lambda, log.p = TRUE) - pnorm(lambda, log.p = TRUE))
}
## Cuantil de nivel p dado el cuantil mu de nivel tau:
## Q_p = mu^{a(p,lambda)/a(tau,lambda)}
qutpn <- function(p, mu, lambda, tau) mu^(a_utpn(p, lambda) / a_utpn(tau, lambda))
rutpn <- function(n, mu, lambda, tau) qutpn(runif(n), mu, lambda, tau)

## ---------- Unit-Weibull: F(y) = tau^{(log y / log mu)^lambda} -----
duw <- function(y, mu, lambda, tau, log = FALSE) {
  r  <- log(y) / log(mu)
  lf <- log(lambda) - log(y) + log(log(tau) / log(mu)) +
        (lambda - 1) * log(r) + r^lambda * log(tau)
  if (log) lf else exp(lf)
}
puw <- function(y, mu, lambda, tau) tau^((log(y) / log(mu))^lambda)
quw <- function(p, mu, lambda, tau) mu^((log(p) / log(tau))^(1 / lambda))

## ---------- UGHN: F(y) = 2[1 - Phi((-log y / theta)^lambda)] -------
dughn <- function(y, mu, lambda, tau, log = FALSE) {
  theta <- -log(mu) / (-qnorm(tau / 2))^(1 / lambda)
  t  <- -log(y) / theta
  lf <- log(2) + dnorm(t^lambda, log = TRUE) + log(lambda) +
        (lambda - 1) * log(t) - log(theta) - log(y)
  if (log) lf else exp(lf)
}
pughn <- function(y, mu, lambda, tau) {
  theta <- -log(mu) / (-qnorm(tau / 2))^(1 / lambda)
  2 * pnorm((-log(y) / theta)^lambda, lower.tail = FALSE)
}
qughn <- function(p, mu, lambda, tau) mu^((qnorm(p / 2) / qnorm(tau / 2))^(1 / lambda))

## ---------- Kumaraswamy (Mitnik y Baek) ----------------------------
dkum <- function(y, mu, lambda, tau, log = FALSE) {
  b  <- log(1 - tau) / log(1 - mu^lambda)
  lf <- log(lambda) + log(b) + (lambda - 1) * log(y) + (b - 1) * log1p(-y^lambda)
  if (log) lf else exp(lf)
}
pkum <- function(y, mu, lambda, tau) {
  b <- log(1 - tau) / log(1 - mu^lambda); 1 - (1 - y^lambda)^b
}
qkum <- function(p, mu, lambda, tau) {
  b <- log(1 - tau) / log(1 - mu^lambda); (1 - (1 - p)^(1 / b))^(1 / lambda)
}

MODELS <- list(
  UTPN  = list(d = dutpn, p = putpn, q = qutpn, lam_tr = identity, lam_inv = identity,
               lam_starts = c(-1, 1, 3, 6)),
  UW    = list(d = duw,   p = puw,   q = quw,   lam_tr = exp, lam_inv = log,
               lam_starts = c(0.5, 2, 5)),
  UGHN  = list(d = dughn, p = pughn, q = qughn, lam_tr = exp, lam_inv = log,
               lam_starts = c(0.5, 2, 5)),
  KUMAR = list(d = dkum,  p = pkum,  q = qkum,  lam_tr = exp, lam_inv = log,
               lam_starts = c(0.5, 2, 5))
)

## ---------- Enlaces ---------------------------------------------------
LINKS <- list(
  logit   = make.link("logit"),
  probit  = make.link("probit"),
  cloglog = make.link("cloglog"),
  loglog  = list(linkfun = function(mu) -log(-log(mu)),
                 linkinv = function(eta) exp(-exp(-eta)))
)

## ---------- Ajuste por maxima verosimilitud --------------------------
## X: matriz de diseno (con intercepto). Z: matriz de diseno para lambda
## (por defecto solo intercepto: lambda constante). Para UTPN, lambda_i = Z gamma.
fit_qr <- function(y, X, tau, model = "UTPN", link = "logit", Z = NULL,
                   hessian = TRUE) {
  M  <- MODELS[[model]]; L <- LINKS[[link]]
  if (is.null(Z)) Z <- matrix(1, length(y), 1, dimnames = list(NULL, "(Intercept)"))
  p  <- ncol(X); q <- ncol(Z)
  eps <- 1e-10
  nll <- function(th) {
    beta <- th[1:p]; gam <- th[p + 1:q]
    mu  <- pmin(pmax(L$linkinv(drop(X %*% beta)), eps), 1 - eps)
    lam <- M$lam_tr(drop(Z %*% gam))
    v <- M$d(y, mu, lam, tau, log = TRUE)
    if (any(!is.finite(v))) return(1e10)
    -sum(v)
  }
  ## valor inicial de beta: regresion cuantilica lineal sobre g(y)
  b0 <- tryCatch(coef(quantreg::rq(L$linkfun(y) ~ X - 1, tau = tau)),
                 error = function(e) coef(lm(L$linkfun(y) ~ X - 1)))
  best <- NULL
  for (l0 in M$lam_starts) {
    st <- c(b0, M$lam_inv(l0), rep(0, q - 1))
    o  <- try(optim(st, nll, method = "BFGS",
                    control = list(maxit = 5000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  o <- try(optim(best$par, nll, method = "Nelder-Mead",
                 control = list(maxit = 20000, reltol = 1e-14)), silent = TRUE)
  if (!inherits(o, "try-error") && o$value < best$value) best <- o
  best <- optim(best$par, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  names(best$par) <- c(colnames(X), paste0("lam:", colnames(Z)))
  V <- NULL
  if (hessian) {
    H <- numDeriv::hessian(nll, best$par)
    V <- tryCatch(solve(H), error = function(e) MASS::ginv(H))
    dimnames(V) <- list(names(best$par), names(best$par))
  }
  structure(list(par = best$par, vcov = V, logLik = -best$value, n = length(y),
                 k = length(best$par), tau = tau, model = model, link = link,
                 p = p, q = q, conv = best$convergence, nll = nll),
            class = "fitqr")
}

## mu_i y lambda_i ajustados
fitted_parts <- function(fit, X, Z = NULL) {
  M <- MODELS[[fit$model]]; L <- LINKS[[fit$link]]
  if (is.null(Z)) Z <- matrix(1, nrow(X), 1)
  beta <- fit$par[1:fit$p]; gam <- fit$par[fit$p + 1:fit$q]
  list(mu = L$linkinv(drop(X %*% beta)), lam = M$lam_tr(drop(Z %*% gam)))
}

## Cuantil condicional de nivel p (cualquier p) a partir de un unico ajuste
predict_q <- function(fit, X, p, Z = NULL) {
  fp <- fitted_parts(fit, X, Z)
  MODELS[[fit$model]]$q(p, fp$mu, fp$lam, fit$tau)
}

## Criterios de informacion (CAIC de Bozdogan corregido; AICc aparte)
ic_table <- function(fit) {
  ll <- fit$logLik; k <- fit$k; n <- fit$n
  c(m2LL = -2 * ll, AIC = -2 * ll + 2 * k, AICc = -2 * ll + 2 * k * n / (n - k - 1),
    BIC = -2 * ll + k * log(n), CAIC = -2 * ll + k * (log(n) + 1),
    HQIC = -2 * ll + 2 * k * log(log(n)))
}

## Perdida check (pinball)
pinball <- function(y, q, tau) mean((y - q) * (tau - (y < q)))
