#!/bin/sh
# Run only inside a fresh experiment directory with ../fastRI from Git.
set -eu
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla test-design.R
for build in two four; do
  src="../source-$build"
  mkdir "$src" "../$build" "../probe-$build"
  cp -R ../fastRI/. "$src/"
  if [ "$build" = four ]; then
    # Only the cutoff changes. All comparisons stay in integer arithmetic.
    test "$(grep -Fc '50LL * k <= n' ../fastRI/src/reuse_pool.h)" = 1
    sed 's/50LL \* k <= n/25LL * k <= n/' ../fastRI/src/reuse_pool.h > "$src/src/reuse_pool.h"
    grep -F '25LL * k <= n' "$src/src/reuse_pool.h"
  fi
  # The timed installation contains no tracing code.
  R CMD INSTALL --preclean --no-multiarch -l "../$build" "$src"
  trace="../probe-$build"
  mkdir -p "$trace/conditional/src" "$trace/check"
  cp "$src"/src/*.h "$trace/conditional/src/"
  sed '/reuse::restore(pool, left, n);/a\
      Rprintf("%d %d\\n", n, k);
' "$src/src/assignment_batch.cpp" > "$trace/conditional/src/assignment_batch.cpp"
  cp probe.cpp "$trace/check/"
  (cd "$trace/check" && R CMD SHLIB probe.cpp)
  cp "$trace"/check/probe.so .
  R_LIBS="$PWD/../$build" Rscript --vanilla test-build.R "$build"
done
echo "finished build tests"
