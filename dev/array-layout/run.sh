#!/bin/bash
set -eo pipefail
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla -e 'print(R.version.string); print(packageVersion("fastRI")); print(.Machine$sizeof.longdouble)'
python3 build.py
R CMD SHLIB spacing.cpp
R CMD SHLIB small.cpp
Rscript --vanilla test-layout.R
for session in 1 2; do
  Rscript --vanilla time.R "$1" "$session"
  Rscript --vanilla test-time.R "$1" "$1-$session.csv" "$session"
done
echo finished
