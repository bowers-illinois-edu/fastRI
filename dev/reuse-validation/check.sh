set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 conditional.py
R CMD SHLIB probe.cpp
Rscript --vanilla test-routes.R
Rscript --vanilla test-analysis.R
mkdir ../rule
R CMD INSTALL --no-multiarch --preclean -l ../rule ../conditional
for build in baseline reuse rule; do
  R_LIBS="$PWD/../$build" Rscript --vanilla test-worker.R "$build"
done
echo "finished validation tests"
