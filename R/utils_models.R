# utils_models.R (flexsurv version) : fractional polynomials, survreg wrappers, influence measures; parametric fitters come from flexsurv
# All likelihoods are full likelihoods on the month scale, including the -sum(delta*log t) Jacobian term,
# so AIC values are comparable across exponential, Weibull, Gompertz, log-logistic, lognormal, gamma, generalized gamma,
# Royston-Parmar and piecewise exponential models. Cox partial likelihoods are never put on this scale.
suppressMessages({library(survival); library(numDeriv)})
source("R/utils_data.R")

CONT <- c("age", "afp", "alb", "bili", "inr", "cr", "plt", "hgb", "size")     # continuous candidates on the raw scale
BIN  <- c("male", "daa", "dm", "htn", "smoking", "ps1", "childB", "multi", "varices", "ascites")
BASEFORM <- c(age = "age", afp = "lafp", alb = "alb", bili = "lbili", inr = "inr", cr = "lcr", plt = "plt", hgb = "hgb", size = "size")
CANDS <- c(unname(BASEFORM), BIN)   # 19 candidates in their pre-specified form (log for the three right-skewed laboratory values)
LABEL <- c(age = "Age (years)", lafp = "log AFP", afp = "AFP", alb = "Albumin (g/dL)", lbili = "log bilirubin", bili = "Bilirubin",
  inr = "INR", lcr = "log creatinine", cr = "Creatinine", plt = "Platelets", hgb = "Hemoglobin (g/dL)", size = "Largest tumor (cm)",
  male = "Male sex", daa = "Prior DAA therapy", dm = "Diabetes", htn = "Hypertension", smoking = "Smoking", ps1 = "ECOG PS >= 1",
  childB = "Child-Pugh B", multi = "Multiple tumors", varices = "Varices", ascites = "Ascites")
add_raw <- function(d) { d$afp <- exp(d$lafp); d$bili <- exp(d$lbili); d$cr <- exp(d$lcr); d }

# ---------- fractional polynomials ----------
FPP <- c(-2, -1, -0.5, 0, 0.5, 1, 2, 3)
fp_scale <- function(x) 10^floor(log10(max(x)))      # FP selection is invariant to scaling; this only avoids overflow
fp_term <- function(x, p, s) { z <- x / s; if (p == 0) log(z) else z^p }
fp_basis <- function(x, pw, s) { if (length(pw) == 1) return(cbind(fp_term(x, pw, s)))
  if (pw[1] == pw[2]) return(cbind(fp_term(x, pw[1], s), fp_term(x, pw[1], s) * log(x / s)))
  cbind(fp_term(x, pw[1], s), fp_term(x, pw[2], s)) }

# ---------- parametric fitters ----------
# flexsurv version: the custom likelihood maximizer and the custom Gompertz, gamma, generalized gamma, Royston-Parmar and piecewise
# exponential fitters are not used. They are replaced by flexsurv::flexsurvreg / flexsurvspline and a Poisson GLM (see utils_flexsurv.R).
# The restricted cubic spline basis below is kept only for documentation of the knot rule; flexsurvspline builds its own basis.
rcs_basis <- function(y, knots, bk) { if (!length(knots)) return(matrix(0, length(y), 0))
  sapply(knots, function(k) { l <- (bk[2] - k) / (bk[2] - bk[1]); pmax(y - k, 0)^3 - l * pmax(y - bk[1], 0)^3 - (1 - l) * pmax(y - bk[2], 0)^3 }) }
rp_knots <- function(dd, m) { y <- log(dd$time[dd$status == 1]); bk <- range(y)
  list(knots = if (m == 0) numeric(0) else unname(quantile(y, seq_len(m) / (m + 1))), bk = bk) }
source("R/utils_flexsurv.R")

# survreg families wrapped on the same full-likelihood scale (survreg's loglik already includes the Jacobian; checked in script 32)
fit_sr <- function(dd, vars, dist) { f <- as.formula(paste("Surv(time, status) ~", if (length(vars)) paste(vars, collapse = " + ") else "1"))
  m <- survreg(f, dd, dist = dist); k <- length(coef(m)) + (dist != "exponential")
  S <- function(te, grid = 1:48) { lp <- predict(m, te, type = "lp"); z <- outer(-lp, log(grid), "+") / m$scale
    switch(dist, weibull = exp(-exp(z)), exponential = exp(-exp(z)), lognormal = 1 - pnorm(z), loglogistic = 1 - plogis(z)) }
  list(model = paste(tools::toTitleCase(dist), "AFT"), fit = m, loglik = m$loglik[2], k = k, AIC = -2 * m$loglik[2] + 2 * k,
       BIC = -2 * m$loglik[2] + k * log(nrow(dd)), BIC_d = -2 * m$loglik[2] + k * log(sum(dd$status)), S = S, lp = function(te) predict(m, te, type = "lp"), vars = vars, sigma = m$scale) }

# per-patient score residuals by numerical differentiation of the individual log-likelihood
score_resid <- function(f) numDeriv::jacobian(f$ll_i, f$par)
influence_ml <- function(f) { U <- score_resid(f); V <- f$V
  dbeta <- U %*% V; LD <- rowSums((U %*% V) * U); R <- crossprod(U); q <- ncol(U)
  hR <- rowSums((U %*% solve(R)) * U); hV <- LD
  list(U = U, dbeta = dbeta, LD = LD, F = hR / (q * (1 - hR)), C = hV / (1 - hV)^2) }

# Gonen-Heller concordance for a PH risk score
gonen_heller <- function(eta) { n <- length(eta); s <- 0; e <- eta
  for (i in 1:(n - 1)) { d <- e[(i + 1):n] - e[i]; a <- ifelse(d < 0, 1 / (1 + exp(d)), 1 / (1 + exp(-d)))
    s <- s + sum(ifelse(d == 0, 0, a)) }
  2 * s / (n * (n - 1)) }
# Royston-Sauerbrei D statistic and R2_D (var(eps) = pi^2/6 for Cox)
rs_D <- function(eta, dd) { r <- rank(eta, ties.method = "random"); z <- qnorm((r - 0.375) / (length(r) + 0.25)) / sqrt(8 / pi)
  f <- coxph(Surv(dd$time, dd$status) ~ z); D <- unname(coef(f)); c(D = D, se = sqrt(vcov(f)[1, 1]), R2D = (D^2 / (8 / pi)) / (D^2 / (8 / pi) + pi^2 / 6)) }
