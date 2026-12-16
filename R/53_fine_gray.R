# 53_fine_gray.R : Fine and Gray model for the cumulative incidence of TACE failure (Collett Sections 12.5-12.6), development only.
`%||%` <- function(a, b) if (length(a) && !is.na(a)) a else b
# Selection uses the four-step strategy with changes in -2 log L of the weighted partial likelihood (12.12), as Collett does for
# x log t terms in Example 12.7; these are approximate likelihood-ratio tests. Robust (sandwich) standard errors are reported.
source("R/utils_cr.R"); set.seed(53)
I <- readRDS("data/_cr_imputed.rds"); dev <- I$dev; CS <- readRDS("results/main/cs_fits.rds")
M <- proc_fg(dev); fgd <- fg_data(dev); A <- add_terms(fgd, M$SEL, M$spec); f <- M$fit; R <- list()
sm <- summary(f)$coefficients; rob <- "robust se" %in% colnames(sm); se <- if (rob) sm[, "robust se"] else sm[, "se(coef)"]
zp <- cox.zph(f, transform = "km"); zpl <- cox.zph(f, transform = "log")
# x log t terms (Section 12.6): split the weighted counting-process data at every failure time so that log t varies within patients
ft <- sort(unique(dev$ctime[dev$cause == 1])); sp <- survSplit(Surv(fgstart, fgstop, fgstatus) ~ ., data = A$df, cut = ft, start = "fgstart", end = "fgstop", event = "fgstatus")
sp$lt <- log(sp$fgstop); base_sp <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(A$terms, collapse = " + "))), data = sp, weights = fgwt)
xlt <- sapply(A$terms, function(v) { sp$ix <- sp[[v]] * sp$lt; g <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(c(A$terms, "ix"), collapse = " + "))), data = sp, weights = fgwt)
  c(coef = unname(coef(g)["ix"]), p = lrp(g, base_sp)) })
# interactions among selected terms at 1%
ints <- NULL; if (length(M$SEL) > 1) { pr <- combn(M$SEL, 2); base <- fg_fit(A$terms, A$df)
  ints <- data.frame(t(apply(pr, 2, function(p) { d2 <- A$df; d2$ix <- d2[[p[1]]] * d2[[p[2]]]; g <- fg_fit(c(A$terms, "ix"), d2); c(a = p[1], b = p[2], p = lrp(g, base)) }))) }
# influence: patient-level delta-betas (collapsed over the finegray rows) and likelihood displacement dfb' V^-1 dfb
dfb <- residuals(f, type = "dfbeta", collapse = A$df$id); V <- vcov(f); LD <- rowSums((dfb %*% solve(V)) * dfb); ids <- sort(unique(A$df$id))
top <- ids[order(-LD)[1:5]]; f5 <- fg_fit(A$terms, A$df[!A$df$id %in% top, ]); infl <- max(abs(exp(coef(f5) - coef(f))), abs(exp(coef(f) - coef(f5))))
sdfb <- sweep(dfb, 2, sqrt(diag(V)), "/")
# observed (Aalen-Johansen) vs mean predicted cumulative incidence in fifths of the linear predictor (adaptation of Section 7.3)
lp <- lp_of(M, dev); Fp <- pred_cif(M, dev, c(12, 24, 36)); g5 <- cut(lp, quantile(lp, 0:5 / 5), include.lowest = TRUE, labels = FALSE)
fifths <- t(sapply(1:5, function(q) c(obs12 = aj_cif(dev[g5 == q, ], 12), pred12 = mean(Fp[g5 == q, 1]), obs24 = aj_cif(dev[g5 == q, ], 24), pred24 = mean(Fp[g5 == q, 2]),
  obs36 = aj_cif(dev[g5 == q, ], 36), pred36 = mean(Fp[g5 == q, 3]))))
# subdistribution vs cause-specific hazard ratios for the same terms (Collett Example 12.7)
csf <- cs_fit(A$terms, add_terms(dev, M$SEL, M$spec)$df, 1); cmp <- data.frame(term = A$terms, SHR = exp(coef(f)), HR_cs = exp(coef(csf)[A$terms]))
cs2 <- cs_fit(A$terms, add_terms(dev, M$SEL, M$spec)$df, 2); cmp$HR_death <- exp(coef(cs2)[A$terms])
R <- list(selection = M$sel[c("step1", "step2_dropped", "step2", "step3_added", "step4", "final")], univariable = M$sel$uni, fp = M$FP, terms = A$terms,
  coef = data.frame(term = rownames(sm), beta = sm[, "coef"], SHR = exp(sm[, "coef"]), se = se, p = 2 * pnorm(-abs(sm[, "coef"] / se)),
    lo = exp(sm[, "coef"] - 1.96 * se), hi = exp(sm[, "coef"] + 1.96 * se), ph_p = zp$table[A$terms, "p"], row.names = NULL),
  robust_se = rob, ph_global = zp$table["GLOBAL", ], ph_global_log = zpl$table["GLOBAL", "p"], xlogt = as.data.frame(t(xlt)), interactions = ints,
  influence_max_SHR_factor = infl, max_abs_std_dfbeta = max(abs(sdfb)), fifths = fifths, max_abs_diff_fifths = max(abs(fifths[, c(1, 3, 5)] - fifths[, c(2, 4, 6)])),
  shr_vs_hr = cmp, baseline_cif = setNames(as.list(1 - exp(-step_at(M$bh, c(12, 24, 36)))), c("12", "24", "36")),
  apparent_dev = quick_perf(Fp[, 2, drop = FALSE], dev, 24))
saveRDS(M, "results/main/fg_fit.rds")
cairo_pdf("results/main/fig/fg_checks.pdf", width = 10, height = 6.6); par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
for (jj in 1:2) { j <- match(c("afp_fp2", "size")[jj], names(coef(f))); plot(zp[j], resid = TRUE, se = TRUE, col = "#c0504d", lwd = 2, ylab = paste("Beta(t),", c("log AFP term", "tumor size")[jj]), xlab = "Time (KM scale)")
  abline(h = coef(f)[j], lty = 3); title(sprintf("(%s) Schoenfeld residuals: %s", letters[jj], c("log AFP term", "tumor size")[jj]), adj = 0, cex.main = 1) }
# time-dependent subhazard ratio per cm of tumor size (Collett Figure 12.5 style)
w <- "size"; sp$ix <- sp[[w]] * sp$lt; g <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(c(A$terms, "ix"), collapse = " + "))), data = sp, weights = fgwt)
tg <- seq(1, 48, .5); Vg <- vcov(g)[c(w, "ix"), c(w, "ix")]; est <- coef(g)[w] + coef(g)["ix"] * log(tg)
seg <- sqrt(Vg[1, 1] + log(tg)^2 * Vg[2, 2] + 2 * log(tg) * Vg[1, 2])
plot(log(tg), exp(est), type = "l", lwd = 2, col = "#1f4e79", ylim = range(exp(c(est - 1.96 * seg, est + 1.96 * seg))), xlab = "Log of months since first TACE", ylab = "Subhazard ratio per cm of tumor size", log = "y")
lines(log(tg), exp(est - 1.96 * seg), lty = 2); lines(log(tg), exp(est + 1.96 * seg), lty = 2); abline(h = 1, lty = 3)
R$tdep_size <- list(coef = unname(coef(g)[w]), coef_logt = unname(coef(g)["ix"]), shr_3m = unname(exp(coef(g)[w] + coef(g)["ix"] * log(3))), shr_24m = unname(exp(coef(g)[w] + coef(g)["ix"] * log(24))))
title("(c) Tumor size: SHR over time", adj = 0, cex.main = 1)
plot(sdfb[, which(A$terms == "size")[1]], pch = 16, cex = .5, col = "grey40", xlab = "Patient (row index)", ylab = "Standardized delta-beta"); abline(h = 0, lty = 3)
title(sprintf("(d) Delta-betas: %s", if ("size" %in% A$terms) "tumor size" else A$terms[1]), adj = 0, cex.main = 1)
plot(LD, pch = 16, cex = .5, col = "grey40", xlab = "Patient (row index)", ylab = "Likelihood displacement"); tt5 <- order(-LD)[1:5]; text(tt5, LD[tt5], tt5, pos = 3, cex = .6)
title("(e) Influence", adj = 0, cex.main = 1)
qc <- c("#1f4e79", "#6a9bc3", "grey50", "#d08c1f", "#c0504d"); plot(NA, xlim = c(0, 48), ylim = c(0, .9), xlab = "Months since first TACE", ylab = "Cumulative incidence of failure")
tg2 <- seq(0, 48, .5); Fg <- pred_cif(M, dev, tg2[-1])
for (q in 1:5) { s <- dev[g5 == q, ]; ci <- cuminc(s$ctime, s$cause, cencode = 0); lines(ci[[1]]$time, ci[[1]]$est, type = "s", col = qc[q], lwd = 1.5)
  lines(tg2[-1], colMeans(Fg[g5 == q, ]), col = qc[q], lty = 2, lwd = 1.5) }
legend("topleft", c(paste("Fifth", 1:5), "solid observed, dashed predicted"), col = c(qc, NA), lwd = 1.5, bty = "n", cex = .65)
title("(f) Observed vs predicted, fifths", adj = 0, cex.main = 1); dev.off()
write_json(R, "results/main/fine_gray.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("53 done\n"); print(R$selection$final); print(R$coef, digits = 3); print(R$ph_global); print(R$xlogt, digits = 3); print(sapply(R$fp, `[[`, "choice")); print(R$shr_vs_hr, digits = 3)
print(round(R$fifths, 3)); print(R$apparent_dev); print(subset(R$interactions, as.numeric(p) < 0.05)); print(R$influence_max_SHR_factor)
