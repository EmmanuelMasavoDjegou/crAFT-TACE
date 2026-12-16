# 52_cs_parametric.R : parametric and flexible parametric models for the cause-specific hazards (Collett Section 12.4.1 with
# Chapters 5-7). The likelihood factorizes by cause (Equation 12.9), so each cause-specific hazard is fitted separately with the
# events of the other cause censored. Families: exponential, Weibull, Gompertz, log-logistic, lognormal, gamma, generalized gamma,
# Royston-Parmar PH and PO (0-5 knots), piecewise exponential. The cumulative incidence of failure from a parametric pair,
# F1(t) = integral of S(u-) dH1(u), S = S1 S2 (Equations 12.3-12.4), is computed by pred_pcs() in utils_cr.R.
source("R/utils_cr.R"); source("R/utils_flexsurv.R"); set.seed(52)
I <- readRDS("data/_cr_imputed.rds"); dev <- I$dev; CS <- readRDS("results/main/cs_fits.rds"); P <- list(); BEST <- list()
fit_families <- function(DD, TERMS) { M <- list()
  for (dz in c("exponential", "weibull", "loglogistic", "lognormal")) M[[dz]] <- fit_sr(DD, TERMS, dz)
  M$gompertz <- fit_gompertz(DD, TERMS); M$gamma <- fit_gg(DD, TERMS, "gamma")
  ga <- fit_gg(DD, TERMS, "none"); gb <- tryCatch(fit_gg(DD, TERMS, "none", start = c(M$gamma$par, Q = M$gamma$sigma)), error = function(e) ga)
  M$gengamma <- if (gb$loglik > ga$loglik) gb else ga; M$gg_weibull <- fit_gg(DD, TERMS, "weibull"); M$gg_lognormal <- fit_gg(DD, TERMS, "lognormal")
  for (m in 0:5) { M[[paste0("rp_h", m)]] <- fit_rp(DD, TERMS, m, "hazard"); M[[paste0("rp_o", m)]] <- fit_rp(DD, TERMS, m, "odds") }
  for (J in c(4, 6, 8, 10)) M[[paste0("pwe", J)]] <- fit_pwe(DD, TERMS, J)
  for (k in names(M)) M[[k]] <- fs_ic(M[[k]], DD); M }
for (k in 1:2) { nm <- c("failure", "death")[k]; m <- CS[[nm]]; A <- add_terms(dev, m$SEL, m$spec)
  DD <- cbind(data.frame(time = dev$ctime, status = as.integer(dev$cause == k)), A$df[A$terms]); TERMS <- A$terms
  M <- fit_families(DD, TERMS)
  keys <- setdiff(names(M), c("gg_weibull", "gg_lognormal"))
  tab <- data.frame(key = keys, k = sapply(M[keys], `[[`, "k"), loglik = sapply(M[keys], `[[`, "loglik"), AIC = sapply(M[keys], `[[`, "AIC"), BIC = sapply(M[keys], `[[`, "BIC"), row.names = NULL)
  tab$dAIC <- tab$AIC - min(tab$AIC); tab$dBIC <- tab$BIC - min(tab$BIC); tab <- tab[order(tab$AIC), ]
  gg <- M$gengamma; lr <- function(a, b) { s <- 2 * (a$loglik - b$loglik); c(stat = s, p = 1 - pchisq(s, 1)) }
  hd <- lapply(M[sapply(M, function(z) !is.null(z$diag))], function(z) z$diag$hess_ok)
  P[[nm]] <- list(aic_table = tab, gg = list(Q = unname(gg$Q), Q_se = unname(gg$se[length(gg$se)]), sigma = unname(gg$sigma),
    vs_weibull = lr(gg, M$gg_weibull), vs_lognormal = lr(gg, M$gg_lognormal), vs_gamma = lr(gg, M$gamma)),
    hess_ok_all = all(unlist(hd)), n_flexsurv_fits = length(hd), terms = TERMS)
  # standardized Cox-Snell residuals for the best model and the Weibull (Chapter 7)
  best <- tab$key[1]; BEST[[nm]] <- list(model = M[[best]], key = best, weibull = M$weibull, terms = TERMS, SEL = m$SEL, spec = m$spec) }
saveRDS(BEST, "results/main/cs_param.rds")

# nested comparison: Royston-Parmar PO splines with m knots reduce to the log-logistic model when m = 0 (and PH splines to the Weibull)
for (nm in c("failure", "death")) { tb <- P[[nm]]$aic_table; ll <- setNames(tb$loglik, tb$key); kk <- setNames(tb$k, tb$key)
  P[[nm]]$rp_vs_base <- lapply(setNames(nm = c(paste0("rp_o", 1:5), paste0("rp_h", 1:5))), function(r) { b0 <- if (grepl("rp_o", r)) "rp_o0" else "rp_h0"
    st <- 2 * (ll[[r]] - ll[[b0]]); c(stat = st, df = kk[[r]] - kk[[b0]], p = 1 - pchisq(st, kk[[r]] - kk[[b0]])) }) }
P$best <- sapply(BEST, `[[`, "key")
write_json(P, "results/main/cs_parametric.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("52 done\n"); for (nm in c("failure", "death")) { cat("\n==", nm, "\n"); print(head(P[[nm]]$aic_table, 10), digits = 5); print(P[[nm]]$gg); print(P[[nm]]$hess_ok_all) }
