set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 private.py
R CMD SHLIB probe.cpp
Rscript --vanilla test-maps.R
for build in baseline numbered batched; do
  src=../src-$build
  if [ "$build" = baseline ]; then
    src=../fastRI
  fi
  mkdir "../$build"
  R CMD INSTALL --no-multiarch --preclean -l "../$build" "$src"
  R_LIBS="$PWD/../$build" Rscript --vanilla test-streams.R "$build"
done
echo "finished tests"
