# utils_cr.R : competing-risks utilities for the TACE-failure study (scripts 50-57).
#   Event of interest (cause 1): TACE failure ("unTACEable progression"). Competing event (cause 2): death without recorded failure.
#   Censored (cause 0): alive without failure at last follow-up. Time origin: first TACE. Time unit: months (30.4375 days).
suppressMessages({library(survival); library(cmprsk); library(prodlim); library(riskRegression); library(jsonlite)})
source("R/utils_models.R")      # candidates, labels, fractional-polynomial helpers, data reading (utils_data.R)
MO <- 30.4375; ALPHA <- 0.15; ALPHA_INT <- 0.01; HOR <- c(12, 24)

# ---------- data ----------
cr_raw <- function() {
  d <- raw_analysis()                                          # same 1,006 patients as the survival study (non-positive OS removed)
  raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
  tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
  endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
  keep <- as.numeric(endd - tace) / MO > 0; raw <- raw[keep, ]; tace <- tace[keep]; endd <- endd[keep]; dead <- dead[keep]
  stopifnot(nrow(raw) == nrow(d))
  fail <- raw[["unTACEable progression"]] == 1; fdate <- as.Date(raw[["time of unTACEable"]])
  after_death <- fail & dead & fdate > endd                    # failure dated after death: failure time set to the date of death
  fdate[after_death] <- endd[after_death]
  d$cause <- ifelse(fail, 1L, ifelse(dead, 2L, 0L))
  d$ctime <- ifelse(fail, as.numeric(fdate - tace), as.numeric(endd - tace)) / MO
  d$fail_after_death <- after_death
  d$bclc <- raw[["BCLC (2022)"]]; d$albi <- raw$ALBI; d$sessions <- suppressWarnings(as.numeric(raw[["number of Tace sessions"]]))
  d$vasc <- raw[["vascular spread"]]; d$ehs <- raw[["Extra hepatic spread"]]
  d }

# imputation of the development cohort: chained equations with both cause indicators and both cause-specific Nelson-Aalen
# cumulative hazards in the imputation model (outcome information enters as recommended for survival outcomes)
impute_train_cr <- function(tr, seed = 21) {
  x <- tr[POOL]; if (!anyNA(x)) return(tr)
  for (v in intersect(bin_vars, names(x))) x[[v]] <- factor(x[[v]])
  for (k in 1:2) { tmp <- data.frame(time = tr$ctime, status = as.integer(tr$cause == k)); x[[paste0("d", k)]] <- tmp$status
    x[[paste0("H", k)]] <- nelsonaalen(tmp, time, status) }
  m <- mice(x, m = 1, maxit = 20, printFlag = FALSE, seed = seed); cx <- complete(m)
  for (v in bin_vars) cx[[v]] <- as.integer(as.character(cx[[v]]))
  tr[POOL] <- cx[POOL]; tr }

# ---------- model fitting ----------
cs_fit <- function(v, data, k = 1) {
  f <- as.formula(paste0("Surv(ctime, cause == ", k, ") ~ ", if (length(v)) paste(v, collapse = " + ") else "1"))
  coxph(f, data = data, ties = "breslow", x = TRUE) }
fg_data <- function(d) { d$fc <- factor(d$cause, 0:2, c("cens", "fail", "death"))
  finegray(Surv(ctime, fc) ~ ., data = d[setdiff(names(d), c("cause", "time", "status"))], etype = "fail") }
fg_fit <- function(v, fgd) {
  f <- as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", if (length(v)) paste(v, collapse = " + ") else "1"))
  coxph(f, data = fgd, weights = fgwt, x = TRUE) }
m2ll <- function(f) -2 * (if (is.null(f$loglik)) 0 else f$loglik[length(f$loglik)])
lrp <- function(big, small) { d <- m2ll(small) - m2ll(big); df <- length(coef(big)) - length(coef(small)); 1 - pchisq(d, df) }

# ---------- Collett's four-step selection (Section 3.6), generic in the fitting function ----------
select4 <- function(fitfun, cands = CANDS, alpha = ALPHA) {
  null <- fitfun(character(0))
  uni <- t(sapply(cands, function(v) { f <- fitfun(v); c(beta = unname(coef(f)), HR = exp(unname(coef(f))), se = sqrt(vcov(f)[1, 1]),
    p = 1 - pchisq(m2ll(null) - m2ll(f), 1)) }))
  s1 <- cands[uni[, "p"] < alpha]; cur <- s1; tr2 <- list()
  repeat { if (!length(cur)) break; f <- fitfun(cur); ps <- sapply(cur, function(v) lrp(f, fitfun(setdiff(cur, v)))); w <- which.max(ps)
    if (ps[w] < alpha) break; tr2[[length(tr2) + 1]] <- c(var = cur[w], p = signif(ps[w], 4)); cur <- cur[-w] }
  s2 <- cur; tr3 <- list()
  repeat { out <- setdiff(cands, cur); if (!length(out)) break; f <- fitfun(cur); ps <- sapply(out, function(v) lrp(fitfun(c(cur, v)), f)); w <- which.min(ps)
    if (ps[w] >= alpha) break; tr3[[length(tr3) + 1]] <- c(var = out[w], p = signif(ps[w], 4)); cur <- c(cur, out[w]) }
  tr4 <- list()
  repeat { changed <- FALSE; f <- fitfun(cur)
    if (length(cur)) { ps <- sapply(cur, function(v) lrp(f, fitfun(setdiff(cur, v)))); w <- which.max(ps)
      if (ps[w] >= alpha) { tr4[[length(tr4) + 1]] <- c(action = "drop", var = cur[w], p = signif(ps[w], 4)); cur <- cur[-w]; next } }
    out <- setdiff(cands, cur); pa <- sapply(out, function(v) lrp(fitfun(c(cur, v)), f)); w <- which.min(pa)
    if (length(pa) && pa[w] < alpha) { tr4[[length(tr4) + 1]] <- c(action = "add", var = out[w], p = signif(pa[w], 4)); cur <- c(cur, out[w]); changed <- TRUE }
    if (!changed) break }
  list(uni = data.frame(var = cands, uni, row.names = NULL), step1 = s1, step2_dropped = tr2, step2 = s2, step3_added = tr3, step4 = tr4, final = cur) }

# ---------- functional form (Section 3.8): detect by grouping into fifths, then fractional polynomials ----------
# fitfun2(vars, data) fits the model on 'data' (patient-level data for cause-specific models, finegray data for Fine-Gray);
# xpat: patient-level values used only for the quintile cut-points.
inv <- setNames(names(BASEFORM), BASEFORM)
fp_choose <- function(fitfun2, data, SEL, xpat) {
  FP <- list(); spec <- list()
  for (b in intersect(SEL, BASEFORM)) { v <- inv[[b]]; x <- data[[v]]; s <- fp_scale(xpat[[v]]); others <- setdiff(SEL, b)
    fitp <- function(pw) { B <- fp_basis(x, pw, s); dd <- data; nm <- paste0("fpz", seq_len(ncol(B))); for (j in seq_len(ncol(B))) dd[[nm[j]]] <- B[, j]; fitfun2(c(others, nm), dd) }
    m1 <- sapply(FPP, function(p) m2ll(fitp(p))); cmb <- combn(FPP, 2); m2 <- apply(cmb, 2, function(pw) m2ll(fitp(pw)))
    base <- m2ll(fitfun2(SEL, data)); best1 <- FPP[which.min(m1)]; best2 <- cmb[, which.min(m2)]
    br <- unique(quantile(xpat[[v]], 0:5 / 5)); g <- cut(x, br, include.lowest = TRUE, labels = FALSE); g[is.na(g)] <- ifelse(x[is.na(g)] < br[1], 1, length(br) - 1)
    dd <- data; dd$gnum <- g; dd$gfac <- factor(g); pg <- lrp(fitfun2(c(others, "gfac"), dd), fitfun2(c(others, "gnum"), dd))
    crit <- qchisq(1 - ALPHA, 1); choice <- "a_priori"; ref <- if (pg < ALPHA) base else -Inf
    if (ref - min(m1) > crit) { choice <- "FP1"; ref <- min(m1) }
    if (ref - min(m2) > qchisq(1 - ALPHA, if (choice == "FP1") 1 else 2)) choice <- "FP2"
    FP[[v]] <- list(apriori = b, p_group_vs_trend = pg, fp1_power = best1, fp2_powers = best2, gain_fp1 = base - min(m1), gain_fp2 = base - min(m2), choice = choice)
    spec[[v]] <- list(base = b, form = choice, powers = switch(choice, a_priori = NA, FP1 = best1, FP2 = best2), scale = s) }
  list(FP = FP, spec = spec) }
make_X <- function(df, SEL, spec) { out <- list()
  for (b in SEL) { v <- if (b %in% BASEFORM) inv[[b]] else NA
    if (is.na(v) || is.null(spec[[v]]) || spec[[v]]$form == "a_priori") { out[[b]] <- df[[b]]; next }
    sp <- spec[[v]]; B <- fp_basis(df[[v]], sp$powers, sp$scale); for (j in seq_len(ncol(B))) out[[paste0(v, "_fp", j)]] <- B[, j] }
  as.data.frame(out) }
add_terms <- function(df, SEL, spec) { X <- make_X(df, SEL, spec); for (nm in names(X)) df[[nm]] <- X[[nm]]; list(df = df, terms = names(X)) }

# ---------- whole development procedures (also used inside the bootstrap) ----------
# Fine-Gray procedure: four-step selection on the subdistribution hazard of failure, then functional form
proc_fg <- function(dev, interactions = FALSE) {
  fgd <- fg_data(dev); S <- select4(function(v) fg_fit(v, fgd)); SEL <- S$final
  F <- fp_choose(function(v, data) fg_fit(v, data), fgd, SEL, dev)
  A <- add_terms(fgd, SEL, F$spec); fit <- fg_fit(A$terms, A$df)
  list(type = "FG", sel = S, SEL = SEL, spec = F$spec, FP = F$FP, terms = A$terms, fit = fit,
       bh = basehaz(fit, centered = FALSE)) }
# cause-specific procedure: separate selection for the failure hazard and for the hazard of death without failure (Section 12.4)
proc_cs_one <- function(dev, k) { S <- select4(function(v) cs_fit(v, dev, k)); SEL <- S$final
  F <- fp_choose(function(v, data) cs_fit(v, data, k), dev, SEL, dev)
  A <- add_terms(dev, SEL, F$spec); fit <- cs_fit(A$terms, A$df, k)
  list(sel = S, SEL = SEL, spec = F$spec, FP = F$FP, terms = A$terms, fit = fit, bh = basehaz(fit, centered = FALSE)) }
proc_cs <- function(dev) list(type = "CS", c1 = proc_cs_one(dev, 1), c2 = proc_cs_one(dev, 2))

# ---------- predicted cumulative incidence of failure, F1(t | x), on a grid ----------
step_at <- function(bh, t) { i <- findInterval(t, bh$time); c(0, bh$hazard)[i + 1] }
lp_of <- function(m, df) { X <- as.matrix(make_X(df, m$SEL, m$spec)); if (!ncol(X)) return(rep(0, nrow(df))); b <- coef(m$fit)[colnames(X)]; b[is.na(b)] <- 0   # aliased term in a resample
  as.numeric(X %*% b) }
pred_cif <- function(M, df, grid = HOR) {
  if (M$type == "FG") { lp <- lp_of(M, df); L0 <- step_at(M$bh, grid); o <- outer(exp(lp), L0); o[is.nan(o)] <- 0; return(1 - exp(-o)) }
  # cause-specific: F1(t) = sum_{s <= t} S(s-) dH1(s), with S = exp(-H1 - H2) (Section 12.3)
  l1 <- lp_of(M$c1, df); l2 <- lp_of(M$c2, df); tt <- sort(unique(c(M$c1$bh$time, M$c2$bh$time)))
  H1 <- step_at(M$c1$bh, tt); H2 <- step_at(M$c2$bh, tt); dH1 <- diff(c(0, H1))
  out <- matrix(NA, nrow(df), length(grid))
  for (i in seq_len(nrow(df))) { h1 <- exp(l1[i]) * H1; h2 <- exp(l2[i]) * H2; h1[H1 == 0] <- 0; h2[H2 == 0] <- 0; Sm <- exp(-c(0, head(h1 + h2, -1)))
    inc <- Sm * exp(l1[i]) * dH1; inc[dH1 == 0 | Sm == 0 | !is.finite(inc)] <- 0          # avoid Inf * 0 when the linear predictor is extreme
    F1 <- cumsum(inc); out[i, ] <- c(0, F1)[findInterval(grid, tt) + 1] }
  pmin(pmax(out, 0), 1) }

# ---------- performance measures for the cumulative incidence of failure ----------
aj_cif <- function(df, t, k = 1) { if (!nrow(df)) return(NA); f <- prodlim(Hist(ctime, cause) ~ 1, data = df)
  as.numeric(predict(f, times = t, cause = k, type = "cuminc")) }
# calibration slope: Fine-Gray regression of failure on cloglog of the predicted F1(t), follow-up censored at t (ideal 1)
cal_slope_cr <- function(F, df, t) { d <- df; x <- log(-log(pmax(pmin(1 - F, 1 - 1e-8), 1e-8)))
  late <- d$ctime > t; d$cause[late] <- 0; d$ctime[late] <- t; d$cll <- x
  fgd <- finegray(Surv(ctime, factor(cause, 0:2)) ~ cll, data = d, etype = "1"); unname(coef(coxph(Surv(fgstart, fgstop, fgstatus) ~ cll, data = fgd, weights = fgwt))) }
score_cr <- function(P, df, times = HOR, contrasts = TRUE, B_null = TRUE) {
  Score(P, formula = Hist(ctime, cause) ~ 1, data = df, cause = 1, times = times, metrics = c("auc", "brier"), summary = "ipa",
    null.model = B_null, conf.int = TRUE, contrasts = contrasts, cens.model = "km", plots = NULL) }
quick_perf <- function(Fmat, df, t = 24) {   # AUC and Brier at one horizon (used inside the bootstrap)
  s <- Score(list(m = Fmat), formula = Hist(ctime, cause) ~ 1, data = df, cause = 1, times = t, metrics = c("auc", "brier"),
    null.model = TRUE, conf.int = FALSE, contrasts = FALSE, cens.model = "km", summary = "ipa")
  b <- s$Brier$score; c(AUC = s$AUC$score$AUC[1], Brier = b$Brier[b$model == "m"], IPA = b$IPA[b$model == "m"]) }
net_benefit_cr <- function(risk, df, pt, t) { tr <- risk >= pt; if (!any(tr)) return(0); p <- mean(tr); Ft <- aj_cif(df[tr, ], t)
  Ft * p - (1 - Ft) * p * pt / (1 - pt) }

# ---------- Fine-Gray with time-dependent effects (Collett Section 12.6): terms x with x log t significant at 5% get beta + gamma log t ----------
fg_split <- function(fgdA, ft) { sp <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., data = fgdA, cut = ft, start = "fgstart", end = "fgstop", event = "fgstatus"); sp$lt <- log(sp$fgstop); sp }
proc_fgtd <- function(dev, M, alpha_td = 0.05) {
  fgd <- fg_data(dev); A <- add_terms(fgd, M$SEL, M$spec); ft <- sort(unique(dev$ctime[dev$cause == 1])); sp <- fg_split(A$df, ft)
  base <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(A$terms, collapse = " + "))), data = sp, weights = fgwt)
  pt <- sapply(A$terms, function(v) { sp$ix <- sp[[v]] * sp$lt; g <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(c(A$terms, "ix"), collapse = " + "))), data = sp, weights = fgwt); lrp(g, base) })
  TD <- A$terms[pt < alpha_td]; for (v in TD) sp[[paste0(v, "_lt")]] <- sp[[v]] * sp$lt
  allv <- c(A$terms, if (length(TD)) paste0(TD, "_lt")); fit <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(allv, collapse = " + "))), data = sp, weights = fgwt)
  b <- coef(fit); eta <- as.numeric(as.matrix(sp[allv]) %*% b); tj <- ft
  ev <- sp$fgstatus == 1; dj <- tapply(sp$fgwt[ev], factor(sp$fgstop[ev], levels = tj), sum); dj[is.na(dj)] <- 0
  den <- tapply(sp$fgwt * exp(eta), factor(sp$fgstop, levels = tj), sum); dL0 <- as.numeric(dj / den); dL0[!is.finite(dL0)] <- 0
  list(type = "FGTD", SEL = M$SEL, spec = M$spec, terms = A$terms, TD = TD, td_p = pt, fit = fit, coef = b, tj = tj, dL0 = dL0) }
pred_fgtd <- function(M, df, grid) { X <- as.matrix(make_X(df, M$SEL, M$spec))[, M$terms, drop = FALSE]
  b0 <- M$coef[M$terms]; g <- if (length(M$TD)) M$coef[paste0(M$TD, "_lt")] else numeric(0)
  base <- as.numeric(X %*% b0); tdx <- if (length(M$TD)) as.matrix(X[, M$TD, drop = FALSE]) %*% g else matrix(0, nrow(X), 1)
  E <- exp(outer(base, rep(1, length(M$tj))) + outer(as.numeric(tdx), log(M$tj)))   # exp(b'x + g'x log t_j)
  L <- E %*% diag(M$dL0, length(M$dL0)); CL <- t(apply(L, 1, cumsum)); idx <- findInterval(grid, M$tj)
  out <- sapply(idx, function(i) if (i == 0) rep(0, nrow(X)) else CL[, i]); out <- matrix(out, nrow(X)); out[is.nan(out)] <- Inf; 1 - exp(-out) }

# ---------- parametric cause-specific pair (Section 12.4.1 with Chapter 5): family per cause chosen by AIC ----------
PFAM <- c("exponential", "weibull", "loglogistic", "lognormal", "gompertz", "gamma", "gengamma")
fit_family <- function(DD, TERMS, fam) { m <- switch(fam, gompertz = fit_gompertz(DD, TERMS), gamma = fit_gg(DD, TERMS, "gamma"), gengamma = fit_gg(DD, TERMS, "none"), fit_sr(DD, TERMS, fam)); fs_ic(m, DD) }
proc_pcs <- function(dev, CSP, fams = PFAM, fixed = NULL) { out <- list(type = "PCS")
  for (k in 1:2) { nm <- c("failure", "death")[k]; m <- CSP[[c("c1", "c2")[k]]]; A <- add_terms(dev, m$SEL, m$spec)
    DD <- cbind(data.frame(time = dev$ctime, status = as.integer(dev$cause == k)), A$df[A$terms])
    ff <- if (!is.null(fixed)) fixed[k] else fams
    fits <- lapply(setNames(nm = ff), function(fm) tryCatch(fit_family(DD, A$terms, fm), error = function(e) NULL)); fits <- fits[!sapply(fits, is.null)]
    best <- names(which.min(sapply(fits, `[[`, "AIC"))); out[[nm]] <- list(model = fits[[best]], key = best, SEL = m$SEL, spec = m$spec, aic = sapply(fits, `[[`, "AIC")) }
  out }
pred_pcs <- function(B, df, grid = HOR, step = 0.25) { u <- seq(step, max(grid), by = step)
  X1 <- add_terms(df, B$failure$SEL, B$failure$spec)$df; X2 <- add_terms(df, B$death$SEL, B$death$spec)$df
  S1 <- matrix(B$failure$model$S(X1, u), nrow(df)); S2 <- matrix(B$death$model$S(X2, u), nrow(df))
  S <- S1 * S2; Sm <- cbind(1, S[, -ncol(S), drop = FALSE]); dH1 <- -t(apply(log(cbind(1, S1)), 1, diff))
  inc <- Sm * dH1; inc[!is.finite(inc)] <- 0; F1 <- t(apply(inc, 1, cumsum)); pmin(pmax(F1[, match(grid, u), drop = FALSE], 0), 1) }
predict_any <- function(M, df, grid = HOR) switch(M$type, FG = pred_cif(M, df, grid), CS = pred_cif(M, df, grid), FGTD = pred_fgtd(M, df, grid), PCS = pred_pcs(M, df, grid))
