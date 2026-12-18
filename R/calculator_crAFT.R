# calculator_crAFT.R : stand-alone calculator for crAFT-TACE (no data or packages needed).
# Predicts the cumulative incidence of TACE failure (with death as a competing event) after the first TACE.
# Inputs, from the pre-procedural assessment before the first TACE:
#   age in years, afp ng/mL, albumin g/dL, bilirubin mg/dL, creatinine mg/dL, hemoglobin g/dL, size = largest tumor diameter in cm,
#   smoking, multiple (more than one tumor), varices, diabetes: 0 = no, 1 = yes.
# Failure part: log-logistic AFT,  S1(t) = 1 / (1 + (t / exp(eta1))^(1 / sigma1))
# Death part:   gamma AFT,         S2(t) = Q(a2, a2 t exp(-eta2)),  a2 = 1 / sigma2^2   (upper regularized incomplete gamma)
# Cumulative incidence of failure: F1(t) = integral_0^t h1(u) S1(u) S2(u) du, computed numerically.
CRAFT <- list(
  f = c(intercept = 2.149087516, age = 0.014650001, afp_m05 = -0.004625352, afp_log = -0.257405830, log_bilirubin = -0.278942960,
        size = -0.196729259, smoking = -0.159703269, multiple = -0.239230124), sigma1 = 0.7519269488,
  d = c(intercept = 3.130669103, log_afp = -0.088252097, albumin = 0.168653062, log_creatinine = 0.221196807, hemoglobin = 0.066975933,
        size = -0.040369220, diabetes = -0.169499355, varices = 0.420774899, smoking = -0.158816013, multiple = -0.124854023,
        log_bilirubin = -0.135902884), sigma2 = 0.6743717887, afp_scale = 1e5)
craft_eta <- function(age, afp, albumin, bilirubin, creatinine, hemoglobin, size, smoking, multiple, varices, diabetes) {
  f <- CRAFT$f; d <- CRAFT$d; z <- afp / CRAFT$afp_scale
  eta1 <- f["intercept"] + f["age"] * age + f["afp_m05"] * z^-0.5 + f["afp_log"] * log(z) + f["log_bilirubin"] * log(bilirubin) +
    f["size"] * size + f["smoking"] * smoking + f["multiple"] * multiple
  eta2 <- d["intercept"] + d["log_afp"] * log(afp) + d["albumin"] * albumin + d["log_creatinine"] * log(creatinine) + d["hemoglobin"] * hemoglobin +
    d["size"] * size + d["diabetes"] * diabetes + d["varices"] * varices + d["smoking"] * smoking + d["multiple"] * multiple + d["log_bilirubin"] * log(bilirubin)
  c(eta1 = unname(eta1), eta2 = unname(eta2)) }
craft_S1 <- function(eta1, t) 1 / (1 + (t / exp(eta1))^(1 / CRAFT$sigma1))
craft_S2 <- function(eta2, t) { a <- 1 / CRAFT$sigma2^2; pgamma(a * t * exp(-eta2), shape = a, lower.tail = FALSE) }
craft_cif <- function(eta, times = c(12, 24), step = 0.25) {          # F1(t) by the product-integral on a 0.25-month grid
  u <- seq(step, max(times), by = step); s1 <- craft_S1(eta[1], u); s2 <- craft_S2(eta[2], u)
  Sm <- c(1, (s1 * s2)[-length(u)]); dH1 <- -diff(log(c(1, s1))); F1 <- cumsum(Sm * dH1)
  setNames(F1[match(times, u)], paste0(times, " months")) }
craft_predict <- function(..., times = c(12, 24, 36)) { eta <- craft_eta(...)
  list(eta = eta, failure_incidence = craft_cif(eta, times), median_time_to_failure_if_no_death = unname(exp(eta[1]))) }
if (sys.nframe() == 0) {   # worked example used in the paper
  print(craft_predict(age = 60, afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5, size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)) }
