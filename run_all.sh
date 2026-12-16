#!/usr/bin/env bash
# Runs the full TACE-failure competing-risks analysis. Requires data/hcc_workbook.xlsx (not distributed).
set -e; cd "$(dirname "$0")"; mkdir -p logs results/main/fig
export LC_ALL=C.UTF-8
Rscript -e 'for (p in c("survival","cmprsk","prodlim","riskRegression","flexsurv","mice","readxl","jsonlite","numDeriv")) if (!requireNamespace(p, quietly = TRUE)) stop("Please install package: ", p)'
for s in 50_cr_data 51_cs_cox 52_cs_parametric 53_fine_gray 54_bootstrap 55_validation; do
  echo "== $s"; Rscript "R/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
echo "All analyses completed."
