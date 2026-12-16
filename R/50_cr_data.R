# 50_cr_data.R : competing-risks data set, cohorts, imputation and descriptive analysis (Collett Sections 12.2-12.3, Chapter 2)
source("R/utils_cr.R"); set.seed(50)
d <- add_raw(cr_raw()); E <- list()
E$n <- nrow(d); E$fail_after_death_set_to_death <- sum(d$fail_after_death)
E$counts <- lapply(split(d, d$period), function(s) as.list(table(factor(s$cause, 0:2, c("censored", "failure", "death_without_failure")))))
E$counts$all <- as.list(table(factor(d$cause, 0:2, c("censored", "failure", "death_without_failure"))))
E$fail_time_months <- as.list(summary(d$ctime[d$cause == 1]))
E$fail_vascular <- sum(d$cause == 1 & d$vasc == 1); E$fail_ehs <- sum(d$cause == 1 & d$ehs == 1); E$fail_neither <- sum(d$cause == 1 & d$vasc == 0 & d$ehs == 0)
E$fail_then_died <- sum(d$cause == 1 & d$status == 1)
# follow-up for the competing-risks outcome: reverse Kaplan-Meier (any event censors follow-up)
E$fu_median <- sapply(split(d, d$period), function(s) unname(summary(survfit(Surv(ctime, cause == 0) ~ 1, s))$table["median"]))

# ---- cohorts and imputation (development only uses its own rows; validation patients imputed one at a time from development rows) ----
dev_raw <- d[d$period == "dev", ]; val_raw <- d[d$period == "val", ]
dev <- add_raw(impute_train_cr(dev_raw)); val <- add_raw(impute_test(dev_raw, val_raw))
saveRDS(list(dev = dev, val = val, dev_raw = dev_raw, val_raw = val_raw), "data/_cr_imputed.rds")

# ---- cumulative incidence (Aalen-Johansen, Equation 12.5) and the naive 1 - Kaplan-Meier (Section 12.2.1) ----
cif_tab <- function(s) { ci <- cuminc(s$ctime, s$cause, cencode = 0); tp <- timepoints(ci, c(12, 24, 36))
  out <- list(); for (k in 1:2) { est <- tp$est[k, ]; se <- sqrt(tp$var[k, ])
    out[[c("failure", "death")[k]]] <- lapply(1:3, function(j) c(est = est[j], lo = est[j] - 1.96 * se[j], hi = est[j] + 1.96 * se[j])) }
  km <- summary(survfit(Surv(ctime, cause == 1) ~ 1, s), times = c(12, 24, 36), extend = TRUE)
  out$naive_failure <- 1 - km$surv; out }
E$cif <- lapply(split(d, d$period), cif_tab)
E$gray_dev_vs_val <- cuminc(d$ctime, d$cause, d$period, cencode = 0)$Tests

# ---- univariable comparisons in the development cohort: Gray's test for the cumulative incidence of failure ----
dq <- dev_raw; gt <- list()
for (v in c(names(BASEFORM), BIN)) { x <- dq[[v]]; ok <- !is.na(x)
  g <- if (v %in% BIN) x[ok] else cut(x[ok], unique(quantile(x[ok], 0:4 / 4)), include.lowest = TRUE, labels = FALSE)
  t1 <- cuminc(dq$ctime[ok], dq$cause[ok], g, cencode = 0)$Tests
  gt[[v]] <- c(stat_fail = t1[1, "stat"], p_fail = t1[1, "pv"], stat_death = t1[2, "stat"], p_death = t1[2, "pv"]) }
E$gray_tests <- gt
qcif <- function(v) { x <- dq[[v]]; br <- unique(quantile(x, 0:4 / 4)); g <- cut(x, br, include.lowest = TRUE, labels = FALSE)
  sapply(1:4, function(q) aj_cif(dq[g == q, ], 24)) }
E$cif24_quartiles <- lapply(setNames(nm = c("afp", "size", "alb", "bili", "inr", "age")), function(v) list(cuts = unname(quantile(dq[[v]], 1:3 / 4)), cif24 = qcif(v)))
E$cif24_binary <- lapply(setNames(nm = c("multi", "varices", "childB", "ascites", "daa")), function(v) sapply(0:1, function(k) aj_cif(dq[dq[[v]] == k & !is.na(dq[[v]]), ], 24)))
# BCLC (descriptive only: BCLC is a staging system, not built to predict TACE failure)
E$bclc <- lapply(split(dq, dq$bclc), function(s) c(n = nrow(s), cif24 = aj_cif(s, 24)))
# ---- shape of the cause-specific hazard of failure (Section 12.4: deaths without failure censored) ----
lt <- cut(dq$ctime, seq(0, 48, 3), right = FALSE); haz <- sapply(levels(lt), function(L) { a <- as.numeric(sub("\\[([0-9.]+),.*", "\\1", L)); b <- a + 3
  atrisk <- dq$ctime >= a; expo <- sum(pmin(dq$ctime[atrisk], b) - a); sum(dq$cause == 1 & dq$ctime >= a & dq$ctime < b) / expo })
E$cs_hazard_3m <- unname(haz)
km1 <- survfit(Surv(ctime, cause == 1) ~ 1, dq); ok <- km1$surv < 1 & km1$surv > 0 & km1$time > 0
z <- log(km1$time[ok]); fw <- lm(log(-log(km1$surv[ok])) ~ z); E$weibull_check <- list(slope = unname(coef(fw)[2]), R2 = summary(fw)$r.squared)
fl <- lm(log((1 - km1$surv[ok]) / km1$surv[ok]) ~ z); fn <- lm(qnorm(1 - km1$surv[ok]) ~ z)
E$dist_R2 <- c(weibull = summary(fw)$r.squared, loglogistic = summary(fl)$r.squared, lognormal = summary(fn)$r.squared)
E$missing <- as.list(colSums(is.na(d[POOL])))

# ---- figures ----
BL <- "#1f4e79"; RD <- "#c0504d"; GR <- "grey40"
cairo_pdf("results/main/fig/cif.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
for (p in c("dev", "val")) { ci <- cuminc(d$ctime[d$period == p], d$cause[d$period == p], cencode = 0)
  lines_fun <- if (p == "dev") plot else lines
  if (p == "dev") plot(NA, xlim = c(0, 60), ylim = c(0, .8), xlab = "Months since first TACE", ylab = "Cumulative incidence")
  lines(ci[[1]]$time, ci[[1]]$est, type = "s", col = BL, lty = ifelse(p == "dev", 1, 2), lwd = 1.8)
  lines(ci[[2]]$time, ci[[2]]$est, type = "s", col = RD, lty = ifelse(p == "dev", 1, 2), lwd = 1.8) }
legend("topleft", c("TACE failure", "Death without failure", "Development (solid)", "Validation (dashed)"), col = c(BL, RD, GR, GR), lty = c(1, 1, 1, 2), lwd = 1.8, bty = "n", cex = .8)
title("(a) Cumulative incidence", adj = 0, cex.main = 1)
ci <- cuminc(dq$ctime, dq$cause, cencode = 0)
plot(ci[[1]]$time, ci[[1]]$est, type = "s", col = BL, lwd = 1.8, xlim = c(0, 60), ylim = c(0, .8), xlab = "Months since first TACE", ylab = "Probability of failure")
lines(km1$time, 1 - km1$surv, type = "s", col = GR, lty = 2, lwd = 1.8)
legend("topleft", c("Aalen-Johansen (correct)", "1 - Kaplan-Meier, deaths censored"), col = c(BL, GR), lty = 1:2, lwd = 1.8, bty = "n", cex = .8)
title("(b) Naive estimate overstates failure", adj = 0, cex.main = 1)
mid <- seq(1.5, 46.5, 3); plot(mid, haz, type = "s", col = BL, lwd = 1.8, xlab = "Months since first TACE", ylab = "Failures per patient-month", ylim = c(0, max(haz) * 1.1))
title("(c) Cause-specific hazard of failure", adj = 0, cex.main = 1); dev.off()

cairo_pdf("results/main/fig/cif_groups.pdf", width = 10, height = 3.4); par(mfrow = c(1, 3), mar = c(4, 4.2, 2.2, 1), cex = .8)
qc <- c(BL, "#6a9bc3", "#d08c1f", RD); unit <- c(afp = "AFP, ng/mL", size = "Tumor size, cm", alb = "Albumin, g/dL"); fmt <- c(afp = "%.0f", size = "%.1f", alb = "%.1f")
for (v in names(unit)) { x <- dq[[v]]; br <- unique(quantile(x, 0:4 / 4)); g <- cut(x, br, include.lowest = TRUE, labels = FALSE); ci <- cuminc(dq$ctime, dq$cause, g, cencode = 0)
  plot(NA, xlim = c(0, 60), ylim = c(0, .8), xlab = "Months since first TACE", ylab = "Cumulative incidence of failure")
  for (q in 1:4) { z <- ci[[paste(q, 1)]]; lines(z$time, z$est, type = "s", col = qc[q], lwd = 1.8) }
  cu <- sprintf(fmt[v], quantile(x, 1:3 / 4)); lg <- c(paste0("≤", cu[1]), paste0(cu[1], "–", cu[2]), paste0(cu[2], "–", cu[3]), paste0(">", cu[3]))
  legend("topleft", lg, col = qc, lwd = 2, bty = "n", cex = .78, title = unit[v])
  pv <- gt[[v]]["p_fail"]; mtext(sprintf("Gray's test P %s", ifelse(pv < .001, "< 0.001", sprintf("= %.3f", pv))), side = 1, line = -1.3, adj = .96, cex = .6)
  title(sprintf("(%s) %s quartiles", letters[match(v, names(unit))], sub(",.*", "", unit[v])), adj = 0, cex.main = 1) }
dev.off()
write_json(E, "results/main/cr_eda.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("50 done\n"); str(E[c("counts", "fail_after_death_set_to_death", "fail_time_months", "fu_median", "dist_R2", "weibull_check")]); print(E$cif$dev); print(E$gray_dev_vs_val)
print(t(sapply(gt, function(z) round(z, 4))))
