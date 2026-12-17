set -eu
export TESTTHAT_EDITION=3 R_LIBS="$PWD/private"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
grep -q '^finished tests' build.log
Rscript --vanilla test-boundary.R
Rscript --vanilla run-boundary.R
