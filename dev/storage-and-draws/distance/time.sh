set -eu
export TESTTHAT_EDITION=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 R_LIBS="$PWD/private"
grep -q '^finished tests' build.log
test "$(shasum -a 256 predictions.csv | cut -d' ' -f1)" = "$1"
Rscript --vanilla -e 'source("distance.R"); stopifnot(valid(read.csv("predictions.csv")))'
# Keep the same timing order, seed rotation and independent score checks.
sed -e 's/source("boundary.R")/source("distance.R")/' \
    -e 's/^cases <- expand.grid.*/cases <- designs()/' \
    -e 's/^invisible(times(read.csv.*/check_times(read.csv("results.csv"))/' \
    run-boundary.R > run.R
Rscript --vanilla run.R
