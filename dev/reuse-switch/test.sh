set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla test-designs.R
for build in baseline reuse; do
  R_LIBS="$PWD/../$build" Rscript --vanilla test-worker.R
done
echo "finished worker tests"
