# utils_flexsurv.R : flexsurv versions of the parametric fitters (version of the analysis that uses no custom likelihood maximization).
# Sourced AFTER utils_models.R; it replaces fit_gg(), fit_gompertz(), fit_rp() and fit_pwe() with functions that fit the models with
#   flexsurv::flexsurvreg (gamma, generalized gamma, Gompertz), flexsurv::flexsurvspline (Royston-Parmar PH and PO) and a Poisson GLM on
#   survSplit data (piecewise exponential). Every function returns an object with the same fields as before, so scripts 32-38 are unchanged:
#   par (our parametrization), V, se, loglik, k, AIC, BIC (n patients), BIC_d (deaths), S(te, grid), lp(te), logS/logh/ll_i (for residuals
#   and score-based influence), sigma, Q, diag, fit (the flexsurv object).
# Parametrizations
#   gamma AFT: flexsurv "gamma" has shape a and rate r with log r = c_rate + x'b. Writing it as log T = eta + sigma*w with the Prentice
#     generalized gamma error and Q = sigma gives sigma = a^(-1/2), eta = -log r - 2 log sigma, so our intercept = c_shape - c_rate,
#     our slopes = -b (log time ratios), log sigma = -c_shape/2 (a linear map; the covariance is transformed with its Jacobian).
#   generalized gamma: flexsurv "gengamma" (mu, sigma, Q) is the Prentice form used in the paper; coefficients are reordered only.
suppressMessages(library(flexsurv))
FS_NOTE <- paste("flexsurv", as.character(packageVersion("flexsurv")))
fs_formula <- function(vars) as.formula(paste("Surv(time, status) ~", if (length(vars)) paste(vars, collapse = " + ") else "1"))
fs_diag <- function(fit) { H <- fit$opt$hessian; ev <- if (is.null(H)) NA else eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
  list(convergence = fit$opt$convergence, engine = FS_NOTE, hess_min_eig = min(ev), hess_cond = max(ev) / min(ev), hess_ok = all(ev > 1e-8)) }
fs_ic <- function(f, dd) { f$AIC <- -2 * f$loglik + 2 * f$k; f$BIC <- -2 * f$loglik + f$k * log(nrow(dd)); f$BIC_d <- -2 * f$loglik + f$k * log(sum(dd$status)); f }
# Covariates are centred and scaled before fitting (the fractional-polynomial AFP term is badly scaled), and the estimates and covariance
# are transformed back exactly afterwards. Each model is refitted from its own solution until the log-likelihood stops improving.
fs_backtransform <- function(fit, vars, loc, ctr, scl) {
  est <- fit$res.t[, "est"]; V <- fit$cov; nm <- rownames(fit$res.t); ib <- match(vars, nm); il <- match(loc, nm)
  A <- diag(length(est)); for (j in seq_along(vars)) { A[ib[j], ib[j]] <- 1 / scl[j]; A[il, ib[j]] <- -ctr[j] / scl[j] }
  fit$res.t[, "est"] <- as.numeric(A %*% est); fit$cov <- A %*% V %*% t(A); dimnames(fit$cov) <- list(nm, nm); fit }
fs_engine <- function(call_fun, dd, vars, loc, inits = NULL, max_refits = 20) {
  ctr <- sapply(dd[vars], mean); scl <- sapply(dd[vars], sd); ds <- dd; for (v in vars) ds[[v]] <- (dd[[v]] - ctr[v]) / scl[v]
  fit <- NULL; for (meth in c("BFGS", "Nelder-Mead")) { fit <- tryCatch(call_fun(ds, meth, inits), error = function(e) NULL); if (!is.null(fit)) break }
  if (is.null(fit)) stop("flexsurv fit failed")
  for (r in seq_len(max_refits)) { f2 <- tryCatch(call_fun(ds, "BFGS", fit$res[, "est"]), error = function(e) NULL)
    if (is.null(f2) || f2$loglik - fit$loglik < 1e-9) break; fit <- f2 }
  fit$refits <- r; fs_backtransform(fit, vars, loc, ctr, scl) }
fs_fit <- function(dd, vars, dist, inits = NULL) {
  loc <- switch(dist, gamma = "rate", gengamma = "mu", gompertz = "rate", weibull = "scale", lnorm = "meanlog", llogis = "scale", exp = "rate")
  fs_engine(function(ds, meth, ini) { a <- list(formula = fs_formula(vars), data = ds, dist = dist, method = meth, control = list(maxit = 20000, reltol = 1e-12))
    if (!is.null(ini)) a$inits <- ini; do.call(flexsurvreg, a) }, dd, vars, loc, inits) }

fit_gg <- function(dd, vars, constraint = c("none", "gamma", "weibull", "lognormal"), start = NULL, ...) {
  constraint <- match.arg(constraint); X1 <- function(te) cbind(1, as.matrix(te[vars])); p <- length(vars)
  if (constraint == "gamma") {
    fit <- fs_fit(dd, vars, "gamma"); cf <- fit$res.t[, "est"]; Vf <- fit$cov          # order: shape(log), rate(log), covariates
    J <- matrix(0, p + 2, p + 2); J[1, 1] <- 1; J[1, 2] <- -1; for (j in seq_len(p)) J[1 + j, 2 + j] <- -1; J[p + 2, 1] <- -0.5
    par <- as.numeric(J %*% cf); names(par) <- c("(Intercept)", vars, "logsigma"); V <- J %*% Vf %*% t(J)
    sig <- exp(par["logsigma"]); Q <- unname(sig)
    logS <- function(par, X, t) { s <- exp(par[p + 2]); a <- 1 / s^2; eta <- as.numeric(X %*% par[1:(p + 1)])
      pgamma(t, shape = a, scale = s^2 * exp(eta), lower.tail = FALSE, log.p = TRUE) }
    logh <- function(par, X, t) { s <- exp(par[p + 2]); a <- 1 / s^2; eta <- as.numeric(X %*% par[1:(p + 1)])
      dgamma(t, shape = a, scale = s^2 * exp(eta), log = TRUE) - logS(par, X, t) }
    model <- "Gamma AFT" }
  else if (constraint == "none") {
    fits <- list(fs_fit(dd, vars, "gengamma"))
    # second start at the gamma solution (Q = sigma), on the standardized covariate scale used inside fs_fit
    if (!is.null(start)) { sc <- sapply(dd[vars], sd); ct <- sapply(dd[vars], mean); b <- start[1 + seq_len(p)]
      st <- c(unname(start[1] + sum(b * ct)), unname(exp(start[p + 2])), unname(exp(start[p + 2])), unname(b * sc))
      fits[[2]] <- tryCatch(fs_fit(dd, vars, "gengamma", inits = st), error = function(e) NULL) }
    fits <- fits[!sapply(fits, is.null)]; fit <- fits[[which.max(sapply(fits, `[[`, "loglik"))]]
    cf <- fit$res.t[, "est"]; ord <- c(1, 3 + seq_len(p), 2, 3)                          # mu, covariates, log sigma, Q
    par <- cf[ord]; names(par) <- c("(Intercept)", vars, "logsigma", "Q"); V <- fit$cov[ord, ord]
    sig <- exp(par["logsigma"]); Q <- unname(par["Q"])
    logS <- function(par, X, t) pgengamma(t, mu = as.numeric(X %*% par[1:(p + 1)]), sigma = exp(par[p + 2]), Q = par[p + 3], lower.tail = FALSE, log.p = TRUE)
    logh <- function(par, X, t) dgengamma(t, mu = as.numeric(X %*% par[1:(p + 1)]), sigma = exp(par[p + 2]), Q = par[p + 3], log = TRUE) - logS(par, X, t)
    model <- "Generalized gamma AFT" }
  else {                                                                                  # Weibull / lognormal special cases, via flexsurv
    fit <- fs_fit(dd, vars, if (constraint == "weibull") "weibull" else "lnorm"); par <- fit$res.t[, "est"]; V <- fit$cov
    sig <- if (constraint == "weibull") 1 / exp(par[1]) else exp(par[2]); Q <- if (constraint == "weibull") 1 else 0
    logS <- logh <- NULL; model <- paste(constraint, "AFT (flexsurv)") }
  f <- list(par = par, V = V, se = sqrt(pmax(diag(V), 0)), loglik = fit$loglik, k = length(fit$res.t[, "est"]), fit = fit, sigma = unname(sig), Q = Q,
            model = model, vars = vars, diag = fs_diag(fit), logS = logS, logh = logh, Xfun = X1)
  if (!is.null(logS)) {
    f$ll_i <- function(pp) dd$status * logh(pp, X1(dd), dd$time) + logS(pp, X1(dd), dd$time)
    f$S <- function(te, grid = 1:48) { Xt <- X1(te); t(sapply(seq_len(nrow(te)), function(i) exp(logS(par, Xt[rep(i, length(grid)), , drop = FALSE], grid)))) }
    f$lp <- function(te) as.numeric(X1(te) %*% par[1:(p + 1)]) }
  else {  # closed forms from the back-transformed estimates (the stored flexsurv object refers to standardized covariates)
    est <- fit$res.t[, "est"]; b <- est[2 + seq_len(p)]
    if (constraint == "weibull") {   # flexsurv order: shape (log), scale (log, location), covariates
      f$lp <- function(te) as.numeric(est[2] + as.matrix(te[vars]) %*% b)
      f$S <- function(te, grid = 1:48) t(sapply(f$lp(te), function(li) exp(-(grid / exp(li))^exp(est[1])))) }
    else {                           # flexsurv order: meanlog (location), sdlog (log), covariates
      f$lp <- function(te) as.numeric(est[1] + as.matrix(te[vars]) %*% b)
      f$S <- function(te, grid = 1:48) t(sapply(f$lp(te), function(li) 1 - pnorm((log(grid) - li) / exp(est[2])))) } }
  fs_ic(f, dd) }

fit_gompertz <- function(dd, vars, ...) {
  fit <- fs_fit(dd, vars, "gompertz"); cf <- fit$res.t[, "est"]; p <- length(vars)         # shape, rate(log), covariates on log rate (PH)
  f <- list(par = cf, V = fit$cov, se = sqrt(pmax(diag(fit$cov), 0)), loglik = fit$loglik, k = length(cf), fit = fit, vars = vars, model = "Gompertz PH", diag = fs_diag(fit))
  f$lp <- function(te) as.numeric(as.matrix(te[vars]) %*% cf[2 + seq_len(p)])
  f$S <- function(te, grid = 1:48) { r <- exp(cf[2] + f$lp(te)); t(sapply(r, function(ri) pgompertz(grid, shape = cf[1], rate = ri, lower.tail = FALSE))) }
  fs_ic(f, dd) }

fit_rp <- function(dd, vars, m, scale = c("hazard", "odds"), ...) {
  scale <- match.arg(scale); p <- length(vars)
  fit <- fs_engine(function(ds, meth, ini) { a <- list(formula = fs_formula(vars), data = ds, k = m, scale = scale, method = meth, control = list(maxit = 20000, reltol = 1e-12))
    if (!is.null(ini)) a$inits <- ini; do.call(flexsurvspline, a) }, dd, vars, "gamma0")
  cf <- fit$res.t[, "est"]; gam <- cf[seq_len(m + 2)]; beta <- cf[m + 2 + seq_len(p)]; kn <- fit$knots
  # since flexsurv 2.3 the covariate effect must be added to the first spline coefficient (the offset/X/beta arguments are ignored)
  gmat <- function(g, off) { G <- matrix(g, length(off), length(g), byrow = TRUE); G[, 1] <- G[, 1] + off; G }
  logS <- function(par, X, t) psurvspline(t, gamma = gmat(par[seq_len(m + 2)], as.numeric(X %*% par[m + 2 + seq_len(p)])), knots = kn, scale = scale, lower.tail = FALSE, log.p = TRUE)
  f <- list(par = cf, V = fit$cov, se = sqrt(pmax(diag(fit$cov), 0)), loglik = fit$loglik, k = length(cf), fit = fit, vars = vars, m = m, scale = scale,
            model = paste0("RP-", scale, " (", m, " knots, flexsurvspline)"), diag = fs_diag(fit), logS = logS, Xfun = function(te) as.matrix(te[vars]),
            kn = list(knots = kn[-c(1, length(kn))], bk = kn[c(1, length(kn))]))
  f$lp <- function(te) as.numeric(as.matrix(te[vars]) %*% beta)
  f$S <- function(te, grid = 1:48) { off <- f$lp(te); t(sapply(off, function(o) psurvspline(grid, gamma = gmat(gam, rep(o, length(grid))), knots = kn, scale = scale, lower.tail = FALSE))) }
  fs_ic(f, dd) }

# piecewise exponential PH model as a Poisson GLM on episode-split data, one record per patient and interval (standard GLM fitting, no custom optimizer).
# Poisson log-likelihood = survival log-likelihood + sum(d_ij * log e_ij), so subtracting that sum recovers the survival log-likelihood exactly.
fit_pwe <- function(dd, vars, J, ...) {
  cuts <- unname(quantile(dd$time[dd$status == 1], seq_len(J - 1) / J)); dd$.id <- seq_len(nrow(dd))
  sp <- survSplit(Surv(time, status) ~ ., data = dd, cut = cuts, episode = "interval", start = "tstart"); sp$expo <- sp$time - sp$tstart
  g <- glm(as.formula(paste("status ~ 0 + factor(interval)", if (length(vars)) paste("+", paste(vars, collapse = " + ")))), family = poisson, offset = log(expo), data = sp)
  ll <- as.numeric(logLik(g)) - sum(sp$status * log(sp$expo)); cf <- coef(g); p <- length(vars); allc <- c(0, cuts, Inf)
  f <- list(par = cf, V = vcov(g), se = sqrt(diag(vcov(g))), loglik = ll, k = length(cf), vars = vars, cuts = allc, model = paste0("Piecewise exponential (", J, " intervals, Poisson GLM)"),
            diag = list(convergence = as.integer(!g$converged), engine = "glm poisson"))
  lam <- exp(cf[seq_len(J)]); f$lp <- function(te) if (p) as.numeric(as.matrix(te[vars]) %*% cf[J + seq_len(p)]) else rep(0, nrow(te))
  H0 <- function(t) sapply(t, function(u) sum(lam * pmax(0, pmin(u, allc[-1]) - allc[-length(allc)])))
  f$S <- function(te, grid = 1:48) exp(-outer(exp(f$lp(te)), H0(grid)))
  fs_ic(f, dd) }
