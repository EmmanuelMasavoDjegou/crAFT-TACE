# 51_cs_cox.R : cause-specific Cox models (Collett Section 12.4 with Chapters 3-4), development cohort only.
#   cause 1: TACE failure (deaths without failure censored); cause 2: death without failure (failures censored).
source("R/utils_cr.R"); set.seed(51)
I <- readRDS("data/_cr_imputed.rds"); dev <- I$dev; R <- list(); FITS <- list()
for (k in 1:2) { nm <- c("failure", "death")[k]
  M <- proc_cs_one(dev, k); FITS[[nm]] <- M
  A <- add_terms(dev, M$SEL, M$spec); dd <- A$df; f <- M$fit; sm <- summary(f)$coefficients
  zp <- cox.zph(f, transform = "km"); zpi <- cox.zph(f, transform = "identity"); zpl <- cox.zph(f, transform = "log")
  # x log t terms added one at a time (Section 4.4.3)
  tt_p <- sapply(A$terms, function(v) { g <- coxph(as.formula(paste0("Surv(ctime, cause == ", k, ") ~ ", paste(A$terms, collapse = " + "), " + tt(", v, ")")),
    data = dd, ties = "breslow", tt = function(x, t, ...) x * log(t)); s <- summary(g)$coefficients; s[nrow(s), "Pr(>|z|)"] })
  # interactions among selected main effects at the 1% level (failure hazard only)
  ints <- NULL; if (k == 1 && length(M$SEL) > 1) { pr <- combn(M$SEL, 2); base <- cs_fit(A$terms, dd, k)
    ints <- data.frame(t(apply(pr, 2, function(p) { d2 <- dd; d2$ix <- d2[[p[1]]] * d2[[p[2]]]; g <- cs_fit(c(A$terms, "ix"), d2, k); c(a = p[1], b = p[2], p = lrp(g, base)) }))) }
  # influence: delta-betas and likelihood displacement u' V u (Section 4.3), refit without the five most influential patients
  U <- residuals(f, type = "score"); V <- vcov(f); LD <- rowSums((U %*% V) * U); top <- order(-LD)[1:5]
  f5 <- cs_fit(A$terms, dd[-top, ], k); infl <- max(abs(exp(coef(f5) - coef(f))), abs(exp(coef(f) - coef(f5))))
  cs <- 1 - exp(-predict(f, type = "expected"))   # Cox-Snell residuals r_C = H_i(t_i)
  rc <- predict(f, type = "expected"); ks <- survfit(Surv(rc, dd$cause == k) ~ 1); okk <- ks$surv > 0
  cs_slope <- unname(coef(lm(-log(ks$surv[okk]) ~ 0 + ks$time[okk])))
  R[[nm]] <- list(selection = M$sel[c("step1", "step2_dropped", "step2", "step3_added", "step4", "final")], univariable = M$sel$uni, fp = M$FP,
    terms = A$terms, coef = data.frame(term = rownames(sm), beta = sm[, "coef"], HR = sm[, "exp(coef)"], se = sm[, "se(coef)"], p = sm[, "Pr(>|z|)"],
      lo = exp(sm[, "coef"] - 1.96 * sm[, "se(coef)"]), hi = exp(sm[, "coef"] + 1.96 * sm[, "se(coef)"]), ph_p = zp$table[A$terms, "p"], row.names = NULL),
    ph_global = zp$table["GLOBAL", ], ph_global_identity = zpi$table["GLOBAL", "p"], ph_global_log = zpl$table["GLOBAL", "p"],
    xlogt_p = as.list(tt_p), interactions = ints, influence_max_HR_factor = infl, cox_snell_slope = cs_slope,
    harrell_c = unname(concordance(f)$concordance), n_events = sum(dd$cause == k)) }
saveRDS(FITS, "results/main/cs_fits.rds")
# null-model martingale residuals against continuous candidates, failure hazard (Section 4.2.2)
f0 <- cs_fit(character(0), dev, 1); mr <- residuals(f0, type = "martingale")
cairo_pdf("results/main/fig/cs_checks.pdf", width = 10, height = 6.6); par(mfrow = c(2, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
for (v in c("afp", "size", "alb")) { x <- dev[[v]]; plot(x, mr, log = if (v == "afp") "x" else "", pch = 16, cex = .4, col = "grey55", xlab = LABEL[v], ylab = "Martingale residual (null model)")
  lines(lowess(x, mr, iter = 0), col = "#1f4e79", lwd = 2); title(sprintf("(%s) %s, failure hazard", letters[match(v, c("afp", "size", "alb"))], LABEL[v]), adj = 0, cex.main = 1) }
f <- FITS$failure$fit; zp <- cox.zph(f, transform = "km"); A <- add_terms(dev, FITS$failure$SEL, FITS$failure$spec)
j <- which.min(zp$table[-nrow(zp$table), "p"]); plot(zp[j], resid = TRUE, se = TRUE, col = "#c0504d", lwd = 2, ylab = paste("Beta(t) for", names(coef(f))[j]), xlab = "Time (KM scale)")
abline(h = coef(f)[j], lty = 3); title(sprintf("(d) Schoenfeld residuals: %s", names(coef(f))[j]), adj = 0, cex.main = 1)
rc <- predict(f, type = "expected"); ks <- survfit(Surv(rc, dev$cause == 1) ~ 1)
plot(ks$time, -log(ks$surv), type = "s", lwd = 2, col = "#1f4e79", xlab = "Cox-Snell residual", ylab = "Cumulative hazard of residual"); abline(0, 1, lty = 2)
title("(e) Cox-Snell residuals, failure", adj = 0, cex.main = 1)
U <- residuals(f, type = "score"); LD <- rowSums((U %*% vcov(f)) * U); plot(LD, pch = 16, cex = .5, col = "grey40", xlab = "Patient (row index)", ylab = "Likelihood displacement")
top <- order(-LD)[1:5]; text(top, LD[top], top, pos = 3, cex = .6); title("(f) Influence, failure hazard", adj = 0, cex.main = 1); dev.off()
write_json(R, "results/main/cs_cox.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("51 done\n"); for (nm in names(R)) { cat("\n==", nm, "\n"); print(R[[nm]]$selection$final); print(R[[nm]]$coef, digits = 3); print(R[[nm]]$ph_global); print(unlist(R[[nm]]$xlogt_p)); print(sapply(R[[nm]]$fp, `[[`, "choice")) }
print(R$failure$interactions)
