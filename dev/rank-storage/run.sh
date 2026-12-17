#!/bin/bash
set -eo pipefail
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla -e 'print(R.version.string); print(packageVersion("fastRI")); print(.Machine$sizeof.longdouble); print(tools::md5sum("scores.csv"))'
python3 generate.py .
R CMD SHLIB spacing.cpp
R CMD SHLIB trial.cpp
Rscript --vanilla test-tails.R
Rscript --vanilla time.R "$1"
Rscript --vanilla test-results.R "$1"
echo finished
