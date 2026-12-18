# 55_validation.R : temporal validation (first TACE 2021-2023) of the four candidate models fixed after development for the cumulative incidence of
# TACE failure, plus a description of the final model. No overall-survival score (HAP, mHAP-II, mHAP-III, ALBI, BCLC, Child-Pugh)
# is used as a comparator, because none was developed to predict TACE failure.
source("R/utils_cr.R"); source("R/utils_flexsurv.R"); set.seed(55)
I <- readRDS("data/_cr_imputed.rds"); dev <- I$dev; val <- I$val; FULL <- readRDS("results/main/final_models.rds"); BT <- fromJSON("results/main/bootstrap.json")
CH <- BT$chosen; MODS <- c(CH, setdiff(c("PCS", "CS", "FGTD", "FG"), CH)); V <- list(chosen = CH)
P <- lapply(FULL[MODS], predict_any, df = val, grid = HOR)
Pl <- lapply(MODS, function(m) P[[m]]); names(Pl) <- MODS
sc <- score_cr(Pl, val, HOR, contrasts = TRUE)
V$auc <- as.data.frame(sc$AUC$score); V$brier <- as.data.frame(sc$Brier$score)
V$auc_contrasts <- as.data.frame(sc$AUC$contrasts); V$brier_contrasts <- as.data.frame(sc$Brier$contrasts)
V$observed <- sapply(HOR, function(t) aj_cif(val, t)); names(V$observed) <- HOR
V$expected <- sapply(MODS, function(m) colMeans(P[[m]])); V$oe <- V$observed / V$expected
V$slope <- sapply(MODS, function(m) sapply(seq_along(HOR), function(j) cal_slope_cr(P[[m]][, j], val, HOR[j]))); rownames(V$slope) <- HOR
V$dev_cif <- sapply(HOR, function(t) aj_cif(dev, t))
# calibration in fifths of predicted 24-month risk
fifths <- function(p) { g <- cut(p, unique(quantile(p, 0:5 / 5)), include.lowest = TRUE, labels = FALSE); t(sapply(sort(unique(g)), function(q) c(pred = mean(p[g == q]), obs = aj_cif(val[g == q, ], 24), n = sum(g == q)))) }
V$fifths <- lapply(setNames(nm = MODS), function(m) fifths(P[[m]][, 2]))
# decision curves at 24 months
pts <- seq(0.10, 0.60, 0.02); F24 <- aj_cif(val, 24)
V$dca <- data.frame(pt = pts, all = F24 - (1 - F24) * pts / (1 - pts), sapply(MODS, function(m) sapply(pts, function(p) net_benefit_cr(P[[m]][, 2], val, p, 24))))
# time-dependent AUC across horizons for the figure
hz <- c(6, 12, 18, 24, 30, 36); P6 <- lapply(FULL[MODS], predict_any, df = val, grid = hz)
sh <- Score(P6, formula = Hist(ctime, cause) ~ 1, data = val, cause = 1, times = hz, metrics = "auc", null.model = FALSE, conf.int = TRUE, cens.model = "km")
V$auc_curve <- as.data.frame(sh$AUC$score)
# development cohort apparent values for the chosen model at both horizons
Pd <- predict_any(FULL[[CH]], dev, HOR); V$dev_apparent <- list(auc = as.data.frame(score_cr(list(m = Pd), dev, HOR, contrasts = FALSE)$AUC$score), expected = colMeans(Pd))

# ---- description of the final model (parametric pair: time ratios; Fine-Gray: subhazard ratios) ----
M <- FULL[[CH]]; desc <- list(type = M$type)
if (M$type == "PCS") for (k in c("failure", "death")) { mm <- M[[k]]$model
  if (!is.null(mm$fit) && inherits(mm$fit, "survreg")) { b <- coef(mm$fit); s <- sqrt(diag(vcov(mm$fit)))[names(b)]
    desc[[k]] <- list(family = M[[k]]$key, est = data.frame(term = names(b), beta = b, se = s, TR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = 2 * pnorm(-abs(b / s)), row.names = NULL), scale = mm$fit$scale)
  } else { b <- mm$par; s <- mm$se; desc[[k]] <- list(family = M[[k]]$key, est = data.frame(term = names(b), beta = b, se = s, TR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s), p = 2 * pnorm(-abs(b / s)), row.names = NULL), sigma = mm$sigma) } }
V$final <- desc
# example patients: cumulative incidence of failure at 10th, 50th, 90th centile of 24-month predicted risk in development
tg <- seq(1, 48, 1); Fd <- predict_any(M, dev, tg); r24 <- Fd[, 24]; ex <- sapply(c(.1, .5, .9), function(q) which.min(abs(r24 - quantile(r24, q))))
V$examples <- lapply(ex, function(i) list(row = i, cif12 = Fd[i, 12], cif24 = Fd[i, 24], cif36 = Fd[i, 36], afp = dev$afp[i], size = dev$size[i], multi = dev$multi[i]))

# ---- figures ----
cl <- setNames(c("#1f4e79", "#4f8a3c", "#d08c1f", "#c0504d"), MODS); lab <- c(PCS = "Parametric cause-specific", CS = "Cause-specific Cox", FGTD = "Fine-Gray, time-dependent", FG = "Fine-Gray")
cairo_pdf("results/main/fig/validation.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
plot(NA, xlim = c(0, .8), ylim = c(0, .8), xlab = "Predicted 24-month risk of failure", ylab = "Observed (Aalen-Johansen)"); abline(0, 1, lty = 3)
for (m in MODS) { f <- V$fifths[[m]]; lines(f[, "pred"], f[, "obs"], type = "b", pch = 16, col = cl[m], lwd = 1.6) }
legend("topleft", lab[MODS], col = cl[MODS], lwd = 1.6, pch = 16, bty = "n", cex = .75); title("(a) Calibration, fifths of risk", adj = 0, cex.main = 1)
ac <- V$auc_curve; plot(NA, xlim = c(5, 37), ylim = c(.5, .85), xlab = "Months since first TACE", ylab = "Time-dependent AUC")
for (m in MODS) { s <- ac[ac$model == m, ]; off <- (match(m, MODS) - 2.5) * .5; lines(s$times + off, s$AUC, type = "b", pch = 16, col = cl[m]); segments(s$times + off, s$lower, s$times + off, s$upper, col = cl[m]) }
abline(h = .5, lty = 3); title("(b) Discrimination over time", adj = 0, cex.main = 1)
d <- V$dca; yl <- c(-.05, max(d[, -1], na.rm = TRUE) + .02); plot(d$pt, d$all, type = "l", lty = 2, col = "grey40", ylim = yl, xlab = "Risk threshold (24 months)", ylab = "Net benefit")
abline(h = 0, col = "grey60"); for (m in MODS) lines(d$pt, d[[m]], col = cl[m], lwd = 1.6); legend("topright", c("Treat all", "Treat none"), lty = c(2, 1), col = c("grey40", "grey60"), bty = "n", cex = .75)
title("(c) Decision curves, 24 months", adj = 0, cex.main = 1); dev.off()
cairo_pdf("results/main/fig/final_model.pdf", width = 6.5, height = 3.4); par(mfrow = c(1, 2), mar = c(4, 4.2, 2.2, 1), cex = .8)
plot(NA, xlim = c(0, 48), ylim = c(0, 1), xlab = "Months since first TACE", ylab = "Predicted cumulative incidence of failure")
for (j in 1:3) lines(tg, Fd[ex[j], ], col = c("#1f4e79", "grey40", "#c0504d")[j], lwd = 2)
legend("topleft", c("10th centile of risk", "Median risk", "90th centile of risk"), col = c("#1f4e79", "grey40", "#c0504d"), lwd = 2, bty = "n", cex = .75); title("(a) Example patients", adj = 0, cex.main = 1)
hist(r24, breaks = 30, col = "#1f4e79", border = "white", main = "", xlab = "Predicted 24-month risk, development", ylab = "Patients"); title("(b) Spread of predicted risk", adj = 0, cex.main = 1); dev.off()
saveRDS(P, "results/main/val_preds.rds")
write_json(V, "results/main/validation.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("55 done; chosen =", CH, "\n"); print(V$auc, digits = 3); print(V$brier, digits = 3); print(V$oe, digits = 3); print(V$slope, digits = 3); print(V$brier_contrasts, digits = 3); print(V$auc_contrasts, digits = 3)
