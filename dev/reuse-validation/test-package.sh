#!/bin/sh
# Run from the package root. The R interface cannot distinguish two
# implementations that preserve the same seeded draws. Trace the actual
# restoration calls in a scratch copy and keep printing out of fastRI.
set -eu
work=$(mktemp -d)
mkdir -p "$work/conditional/src" "$work/routes" "$work/pool"
cp src/*.h "$work/conditional/src/"
sed '/reuse::restore(pool, left, n);/a\
      Rprintf("%d %d\\n", n, k);
' src/assignment_batch.cpp > "$work/conditional/src/assignment_batch.cpp"
cp dev/reuse-validation/probe.cpp dev/reuse-validation/designs.R dev/reuse-validation/test-routes.R "$work/routes/"
cp dev/reuse-units/probe.cpp dev/reuse-units/test-pool.R src/reuse_pool.h "$work/pool/"
export TESTTHAT_EDITION=3
(cd "$work/routes" && R CMD SHLIB probe.cpp && Rscript --vanilla test-routes.R)
(cd "$work/pool" && R CMD SHLIB probe.cpp && Rscript --vanilla test-pool.R)
