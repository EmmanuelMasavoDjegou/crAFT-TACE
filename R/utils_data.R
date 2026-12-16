# utils_data.R : data reading, imputation and generalized gamma density/survival functions used by scripts 30-36.
#   impute_train(): chained-equation imputation of the development cohort (outcome and Nelson-Aalen hazard in the imputation model)
#   impute_test():  validation patients imputed one at a time from development rows only (predictor-only model, mice "ignore")
suppressMessages({library(survival); library(mice); library(readxl)})
#   test-set predictors are imputed from a predictor-only imputation model estimated on the training rows (mice 'ignore'), never with test outcomes
POOL <- c("age", "male", "daa", "dm", "htn", "smoking", "ps1", "lafp", "alb", "lbili", "inr", "lcr", "plt", "hgb", "childB", "size", "multi", "varices", "ascites")

# ---- raw analysis data with missing values left in place (same rows and order as data/analysis.csv) ----
raw_analysis <- function() {
  raw <- as.data.frame(read_excel("data/hcc_workbook.xlsx", .name_repair = "minimal")); names(raw) <- trimws(names(raw))
  MO <- 30.4375; tace <- as.Date(raw[["Date of first TACE"]]); dead <- raw$dead == 1
  endd <- as.Date(ifelse(dead, as.Date(raw[["date of death"]]), as.Date(raw[["last date of fu"]])), origin = "1970-01-01")
  d <- data.frame(time = as.numeric(endd - tace) / MO, status = as.integer(dead), period = ifelse(tace < as.Date("2021-01-01"), "dev", "val"),
    year = as.integer(format(tace, "%Y")), mhap3 = log(-log(raw[["mHAP3 (1st year)"]] / 100)),
    m3_1y = raw[["mHAP3 (1st year)"]] / 100, m3_3y = raw[["mHAP3 (3rd year)"]] / 100,
    age = raw$Age, male = as.integer(raw$Gender == 1), daa = raw$DAA, dm = raw$DM, htn = raw$HTN,
    smoking = raw$Smoking, ps1 = as.integer(raw$PS >= 1), lafp = log(raw$AFP), alb = raw$Alb,
    lbili = log(raw[["Total Bilirubin"]]), inr = raw$INR, lcr = log(raw$cr), plt = raw$Plt, hgb = raw$hgb,
    childB = as.integer(raw[["Child-Pugh Class"]] == 2), size = raw[["Tumor size"]],
    multi = as.integer(raw[["Tumor number"]] == 2), varices = raw$Varices, ascites = raw$Ascites)
  d <- d[d$time > 0, ]; d$id <- seq_len(nrow(d)); rownames(d) <- NULL; d }

bin_vars <- c("daa", "dm", "htn", "smoking")
impute_train <- function(tr, seed = 11) {
  x <- tr[POOL]; if (!anyNA(x)) return(tr)
  for (v in intersect(bin_vars, names(x))) x[[v]] <- factor(x[[v]])
  x$status <- tr$status; x$H <- nelsonaalen(tr, time, status)
  m <- mice(x, m = 1, maxit = 20, printFlag = FALSE, seed = seed); cx <- complete(m)
  for (v in bin_vars) cx[[v]] <- as.integer(as.character(cx[[v]]))
  tr[POOL] <- cx[POOL]; tr }
# test-set imputation, one patient at a time: each incomplete test patient is imputed from the training rows plus that patient alone
# (predictor-only chained equations, training rows define the imputation models and donors; mice 'ignore' for the patient's row).
# Imputing all test patients together would let starting values and the random path of the chain depend on other test patients.
impute_test <- function(tr_raw, te, seed = 12) {
  inc <- which(!complete.cases(te[POOL])); if (!length(inc)) return(te)
  for (k in seq_along(inc)) { i <- inc[k]; one <- impute_test_batch(tr_raw, te[i, , drop = FALSE], seed = seed * 1000 + k); te[i, POOL] <- one[1, POOL] }
  te }
impute_test_batch <- function(tr_raw, te, seed = 12) {      # predictor-only model, estimated on training rows only
  if (!anyNA(te[POOL])) return(te)
  x <- rbind(tr_raw[POOL], te[POOL]); for (v in bin_vars) x[[v]] <- factor(x[[v]])
  ign <- c(rep(FALSE, nrow(tr_raw)), rep(TRUE, nrow(te)))
  m <- mice(x, m = 1, maxit = 20, printFlag = FALSE, seed = seed, ignore = ign); cx <- complete(m)[ign, ]
  for (v in bin_vars) cx[[v]] <- as.integer(as.character(cx[[v]]))
  te[POOL] <- cx[POOL]; te }

# ---- generalized gamma AFT (Prentice parametrisation; Q = 0 lognormal, Q = 1 Weibull) ----
gg_S <- function(w, Q) { if (abs(Q) < 1e-5) return(1 - pnorm(w)); g <- Q^-2; u <- g * exp(Q * w)
  if (Q > 0) pgamma(u, g, lower.tail = FALSE) else pgamma(u, g) }
gg_logf <- function(w, Q, s, lt) { if (abs(Q) < 1e-5) return(dnorm(w, log = TRUE) - log(s) - lt); g <- Q^-2
  log(abs(Q)) + g * log(g) - lgamma(g) + g * (Q * w - exp(Q * w)) - log(s) - lt }

# fit one AFT model; returns log-likelihood, number of parameters and a predictor of S(t) on the 1..48-month grid
