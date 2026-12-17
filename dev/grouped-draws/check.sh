set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 private.py
cp ../fastRI/src/reuse_pool.h .
cat original-probe.cpp group-probe.cpp >probe.cpp
R CMD SHLIB probe.cpp
Rscript --vanilla test-maps.R
Rscript --vanilla test-plan.R
for build in baseline greedy planned; do
  mkdir "../$build"
  src=../fastRI
  if [ "$build" != baseline ]; then
    src="../src-$build-trace"
  fi
  R CMD INSTALL --no-multiarch --preclean -l "../$build" "$src"
  R_LIBS="$PWD/../$build" Rscript --vanilla test-streams.R "$build"
  if [ "$build" != baseline ]; then
    R CMD INSTALL --no-multiarch --preclean -l "../$build" "../src-$build"
  fi
done
echo "finished tests"
