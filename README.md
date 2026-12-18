<p align="center">
  <img src="images/banner.png" alt="crAFT-TACE: competing-risks prediction of failure of transarterial chemoembolization" width="100%">
</p>

## crAFT-TACE: Predicting Failure of Transarterial Chemoembolization

Code for the paper **"A Competing-Risks Accelerated Failure Time Model for Predicting Treatment Failure in Patients With Hepatocellular Carcinoma Following Initial Transarterial Chemoembolization"** (Djegou & Shiha).
Repository: <https://github.com/EmmanuelMasavoDjegou/crAFT-TACE> · License: MIT · Cite: `CITATION.cff`

**crAFT-TACE** is the final model: a **c**ompeting-**r**isks **a**ccelerated **f**ailure **t**ime model for patients treated with **TACE**.
It combines a log-logistic AFT model for the time to TACE failure with a gamma AFT model for the time to death without failure,
and gives each patient's probability that TACE fails by 12 or 24 months, accounting for the competing risk of death.

The study models **TACE failure** ("unTACEable progression") **from the first TACE session**, with **death without failure as a competing event**.
It asks four questions:

- **RQ1. Incidence.** How often and how soon does TACE fail, and how much does a naive Kaplan–Meier analysis (deaths treated as censored) overstate it?
- **RQ2. Predictors.** Which baseline factors affect the hazard of failure, the hazard of death without failure, and the cumulative incidence of failure?
- **RQ3. Model structure.** Do proportional (sub)hazards hold, and which competing-risks model predicts best: Fine–Gray, Fine–Gray with time-dependent effects, cause-specific Cox, or parametric cause-specific?
- **RQ4. Validation.** How well does the selected model predict failure in patients treated later?

Overall-survival scores (HAP, mHAP-II, mHAP-III, ALBI, BCLC, Child–Pugh) are **not** used as comparators, because none of them was developed to predict TACE failure.

> **Patient data are not included.** The data come from a single Egyptian TACE center and
> cannot be shared publicly. To run, the scripts need the center's workbook (`data/hcc_workbook.xlsx`).
> The JSON files in `results/main/` contain aggregate results only.

## Key terms

Plain-language definitions for readers less familiar with the statistical or the clinical vocabulary (the same definitions appear in Table 1 of the paper).

**Clinical terms**

- **AFP, varices.** Alpha-fetoprotein, a blood tumor marker; esophageal varices, dilated veins caused by portal hypertension in chronic liver disease.
- **TACE failure.** Here, progression judged by the treating team to be no longer suitable for further TACE ("unTACEable progression"), recorded in the clinical database.
- **cTACE, mRECIST.** Conventional TACE with Lipiodol; mRECIST grades the response of the viable, contrast-enhancing tumor on imaging.
- **Child–Pugh, ALBI, BCLC.** Liver-function grades (Child–Pugh, ALBI) and the Barcelona Clinic Liver Cancer staging system.

**Statistical terms**

- **Competing event.** An event that prevents the event of interest from happening; here, death before TACE failure.
- **Cumulative incidence.** The probability of having had TACE failure by a given time, taking into account that some patients die first.
- **Naive estimate.** One minus the Kaplan–Meier estimate with deaths treated as censored; it overstates the risk of failure because it assumes that patients who died could still have failed.
- **Cause-specific hazard.** The instantaneous rate of one event (failure, or death without failure) among patients still free of both events; it describes how a factor affects that event directly.
- **Subdistribution hazard (Fine–Gray).** A hazard defined so that its effects translate directly into the cumulative incidence; it describes the net effect of a factor on the probability of failure.
- **Accelerated failure time model, time ratio.** A model in which characteristics stretch or shrink the time to an event; a time ratio of 0.8 means a 20% shorter time to that event.
- **Discrimination (AUC).** How well predicted risks separate patients who have TACE failure by a given time from those who do not (0.5 = chance, 1 = perfect).
- **Calibration (O/E, slope).** Agreement between predicted and observed risks: O/E is observed over expected events (ideal 1); a slope below 1 means predictions too extreme.
- **Brier score, IPA.** The Brier score is the average squared error of predicted probabilities (lower is better). The index of prediction accuracy (IPA) is the percentage reduction in Brier score relative to predicting the same average risk for everyone.
- **Bootstrap optimism.** Over-estimation of performance when a model is tested on its own data, estimated by repeating the whole analysis in resamples.
- **Net benefit, decision curve.** Benefit of using the model to decide, at a chosen risk threshold, counting true positives and penalizing false positives.

## Files

| File | What it does |
|---|---|
| `R/50_cr_data.R` | Builds the competing-risks data (failure, death without failure, censored), splits the cohorts, imputes, estimates cumulative incidence (Aalen–Johansen), the naive 1 − Kaplan–Meier, Gray's tests and the cause-specific hazard |
| `R/51_cs_cox.R` | Cause-specific Cox models for failure and for death without failure: four-step selection, fractional polynomials, interactions, residuals, influence, proportional-hazards tests |
| `R/52_cs_parametric.R` | Parametric and flexible parametric models for each cause-specific hazard; AIC/BIC table; nested generalized gamma and spline tests |
| `R/53_fine_gray.R` | Fine and Gray model: four-step selection, functional form, Schoenfeld residuals, *x* log *t* tests, time-dependent subhazard ratio, influence, observed vs predicted incidence |
| `R/54_bootstrap.R` | Bootstrap (200 resamples) of the four complete procedures; optimism-corrected AUC, Brier, IPA and calibration slope; pre-specified choice of the final model |
| `R/55_validation.R` | Temporal validation (2021–2023) of the four candidate models, fixed after development; final-model coefficients and figures |
| `R/calculator_crAFT.R` | Stand-alone calculator (base R only): cumulative incidence of TACE failure, accounting for death, for one patient |
| `R/utils_cr.R` | Competing-risks data, selection, Fine–Gray (with and without time-dependent effects), cause-specific and parametric cumulative incidence, performance measures |
| `R/utils_flexsurv.R`, `R/utils_models.R`, `R/utils_data.R` | Parametric fitters (`flexsurv`, `survreg`), fractional polynomials, data reading and imputation (shared with gAFT-TACE) |
| `run_all.sh` | Runs everything in order |
| `images/banner.png` | Header image for this README (figures from the paper) |

## Using the model for one patient

`R/calculator_crAFT.R` needs no data and no packages. Values come from the pre-procedural assessment before the first TACE.

```r
source("R/calculator_crAFT.R")
craft_predict(age = 60, afp = 25, albumin = 3.5, bilirubin = 1.1, creatinine = 0.9, hemoglobin = 12.5,
              size = 5, smoking = 0, multiple = 1, varices = 0, diabetes = 1)
# risk of TACE failure 17% (1 y), 32% (2 y), 40% (3 y)
```

Units: age years, AFP ng/mL, albumin and hemoglobin g/dL, bilirubin and creatinine mg/dL, size cm, binary inputs 0/1. The calculator reproduces the fitted model to within 1e-7. See the Recommendations section of the paper before clinical use.

## How to run

1. Place the center's workbook in `data/hcc_workbook.xlsx` (not distributed).
2. Open a terminal in this folder.
3. Run everything (about 100 minutes on 2 cores, most of it the bootstrap; set `NBOOT=20` for a quick check):

```bash
bash run_all.sh
```

**Requirements:** R 4.3.3 with `survival` 3.5-8, `cmprsk` 2.2-11, `prodlim` 2023.8.28, `riskRegression` 2023.12.21,
`flexsurv` 2.4.0, `mice` 3.16.0, `readxl`, `jsonlite` and `numDeriv`. Exact versions are in `results/main/session_info.txt`.

## Analysis sequence

The analysis follows Collett, *Modelling Survival Data in Medical Research* (4th ed., 2023), Chapters 1–7, applied to competing risks as in Chapter 12.

| Stage | What is done |
|---|---|
| 1 | **Cumulative incidence:** Aalen–Johansen estimates for both events; naive 1 − Kaplan–Meier for comparison; Gray's tests by quartile |
| 2 | **Cause-specific Cox models:** separate four-step selection (15%) for each event; fractional polynomials; interactions at 1% |
| 3 | **Checks:** Cox–Snell and martingale residuals, influence, Schoenfeld residuals and *x* log *t* terms |
| 4 | **Parametric cause-specific models:** exponential, Weibull, Gompertz, log-logistic, lognormal, gamma, generalized gamma, Royston–Parmar PH/PO, piecewise exponential |
| 5 | **Fine and Gray model:** selection on the subdistribution hazard, checks of proportional subhazards, time-dependent effects |
| 6 | **Model choice:** bootstrap of each complete procedure; highest optimism-corrected IPA at 24 months |
| 7 | **Temporal validation:** AUC, Brier, IPA, O/E, calibration slope, calibration in fifths and decision curves at 12 and 24 months |

## Main results

- **Incidence:** 18.4% of patients had TACE failure by 12 months and 31.0% by 24 months (development cohort). Censoring deaths overstates this by up to about 5 percentage points at 3 years.
- **Predictors:** tumor size and AFP drive failure, and their effects weaken with time. Varices, albumin and hemoglobin affect death without failure, not failure.
- **Model structure:** proportional cause-specific hazards (P = 0.016) and proportional subdistribution hazards (P < 0.001) were rejected. The log-logistic model fitted the failure hazard best (Weibull, lognormal and gamma rejected within the generalized gamma family).
- **Model choice:** crAFT-TACE (parametric cause-specific pair) had the highest optimism-corrected IPA (0.068; cause-specific Cox 0.059; time-dependent Fine–Gray 0.059; Fine–Gray 0.046).
- **Temporal validation (2021–2023):** AUC 0.645 at 12 months and 0.615 at 24 months; IPA 3.9% and 2.0%; calibration slope about 0.6. No candidate predicted significantly better than the overall incidence.
- **Conclusion:** baseline variables predict TACE failure only weakly. crAFT-TACE is a competing-risks benchmark for models that use on-treatment information.

## Notes

- **Competing risks done properly.** The naive Kaplan–Meier estimate is shown only to illustrate its bias; all predictions are cumulative incidences.
- **Checked computations.** The cause-specific cumulative incidence matches `riskRegression::CSC` to 10⁻¹⁵, and the time-dependent Fine–Gray predictor reduces to the ordinary Fine–Gray predictor when no time-dependent terms are added.
- **Numerical guards.** In some bootstrap resamples the fractional-polynomial terms extrapolate to extreme values; predicted risks are then bounded to [0, 1] and infinite hazards handled explicitly, so every resample completes.
- **Selection is unstable.** The Fine–Gray procedure produced 197 different predictor sets in 200 resamples; the README and the paper report selection frequencies.

## Related papers

- Uses the cohort, baseline variables and imputation of: Djegou E, Shiha A. *Development of an Accelerated Failure Time Model for Overall Survival after Transarterial Chemoembolization and Temporal Validation against mHAP-III* (gAFT-TACE). **[Journal, volume, pages, DOI and link to be added upon publication]**

## Citation

See `CITATION.cff`. Companion study on overall survival: gAFT-TACE (<https://github.com/EmmanuelMasavoDjegou/gAFT-TACE>).

## Contact

Emmanuel Djegou (emmanueldjegou5@gmail.com) · Ahmed Shiha, Ph.D. (Ahmedgshiha@gmail.com)
