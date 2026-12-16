# 54_bootstrap.R : bootstrap internal validation of the four complete development procedures (selection, functional form,
# time-dependent terms, parametric family) and the pre-specified choice of the final model: the candidate with the highest
# optimism-corrected index of prediction accuracy (IPA) for the 24-month cumulative incidence of failure.
#   FG   : Fine-Gray model (12.5)                FGTD : Fine-Gray with x log t terms for terms violating proportional subhazards (12.6)
#   CS   : cause-specific Cox pair (12.4)        PCS  : parametric cause-specific pair, family per cause by AIC (12.4.1, Chapter 5)
source("R/utils_cr.R"); source("R/utils_flexsurv.R"); suppressMessages(library(parallel))
B <- as.integer(Sys.getenv("NBOOT", "200")); I <- readRDS("data/_cr_imputed.rds"); dev <- I$dev; T0 <- 24
run_all <- function(d) { fg <- proc_fg(d); cs <- proc_cs(d)
  list(FG = fg, FGTD = proc_fgtd(d, fg), CS = cs, PCS = proc_pcs(d, cs)) }
perf <- function(M, d) { F <- predict_any(M, d, T0); q <- quick_perf(F, d, T0); c(q, slope = cal_slope_cr(F[, 1], d, T0)) }
cat("full-data fits\n"); FULL <- run_all(dev); APP <- t(sapply(FULL, perf, d = dev))
one <- function(b) { set.seed(5400 + b); i <- sample(nrow(dev), replace = TRUE); db <- dev[i, ]; db$id <- seq_len(nrow(db))
  r <- tryCatch({ Mb <- run_all(db)
    list(app = t(sapply(Mb, perf, d = db)), test = t(sapply(Mb, perf, d = dev)),
      sel = list(FG = Mb$FG$SEL, CS1 = Mb$CS$c1$SEL, CS2 = Mb$CS$c2$SEL), afp = c(FG = Mb$FG$spec$afp$form %||% "excluded", CS1 = Mb$CS$c1$spec$afp$form %||% "excluded"),
      td = Mb$FGTD$TD, fam = c(failure = Mb$PCS$failure$key, death = Mb$PCS$death$key)) }, error = function(e) list(error = conditionMessage(e)))
  r }
`%||%` <- function(a, b) if (is.null(a)) b else a
res <- list(); chunks <- split(seq_len(B), ceiling(seq_len(B) / 10))
for (ch in chunks) { res <- c(res, mclapply(ch, one, mc.cores = 2)); saveRDS(res, "results/main/_boot_partial.rds"); cat(length(res), "resamples\n") }
ok <- res[sapply(res, function(z) is.null(z$error))]; nb <- length(ok)
OPT <- Reduce(`+`, lapply(ok, function(z) z$app - z$test)) / nb
COR <- APP - OPT; ranking <- sort(COR[, "IPA"], decreasing = TRUE)
selfreq <- function(key) { v <- unlist(lapply(ok, function(z) z$sel[[key]])); round(100 * table(factor(v, levels = CANDS)) / nb, 1) }
famf <- function(k) round(100 * table(sapply(ok, function(z) z$fam[[k]])) / nb, 1)
BT <- list(B = B, n_ok = nb, errors = unique(unlist(lapply(res, `[[`, "error"))), apparent = APP, optimism = OPT, corrected = COR, chosen = names(ranking)[1], ranking = ranking,
  sel_freq = list(FG = as.list(selfreq("FG")), CS1 = as.list(selfreq("CS1")), CS2 = as.list(selfreq("CS2"))),
  afp_nonlinear = c(FG = mean(sapply(ok, function(z) z$afp[["FG"]] %in% c("FP1", "FP2"))), CS1 = mean(sapply(ok, function(z) z$afp[["CS1"]] %in% c("FP1", "FP2")))) * 100,
  td_freq = as.list(round(100 * table(unlist(lapply(ok, `[[`, "td"))) / nb, 1)), fam_failure = as.list(famf("failure")), fam_death = as.list(famf("death")),
  n_distinct_FG_sets = length(unique(sapply(ok, function(z) paste(sort(z$sel$FG), collapse = "+")))),
  FG_set_reproduced = mean(sapply(ok, function(z) setequal(z$sel$FG, FULL$FG$SEL))) * 100)
saveRDS(FULL, "results/main/final_models.rds")
write_json(BT, "results/main/bootstrap.json", auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat("54 done\n"); print(round(APP, 4)); print(round(OPT, 4)); print(round(COR, 4)); print(ranking); str(BT[c("fam_failure", "fam_death", "td_freq", "afp_nonlinear")])
