# Run in a new directory beside the previous study's private library.
# One directory per phase keeps the timing files separate.
set -eu
phase="$1"
export TESTTHAT_EDITION=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 R_LIBS="$PWD/private"
grep -q '^finished tests' build.log
case "$phase" in
  initial) Rscript --vanilla test-predict.R ;;
  held)
    # The caller supplies the digest recorded before any validation run.
    test "$(shasum -a 256 predictions.csv | cut -d' ' -f1)" = "$2"
    Rscript --vanilla -e 'source("predict.R"); stopifnot(check_saved("predictions.csv"))'
    ;;
  *) exit 2 ;;
esac
mkdir "$phase"
cp predict.R boundary.R analysis-range.R study.R "$phase/"
ln -s ../private "$phase/private"
# Reuse all previous timing, warmup, order rotation and assignment checks.
# Change only the design list, the warmup size and the final grid check.
sed -e 's/source("boundary.R")/source("predict.R")/' \
    -e 's/request(1024, 410,/request(2048, 820,/' \
    -e 's/^cases <- expand.grid.*/cases <- designs_for(commandArgs(TRUE)[1])/' \
    -e 's/^invisible(times(read.csv.*/check_times(read.csv("results.csv"), commandArgs(TRUE)[1])/' \
    run-boundary.R > "$phase/run.R"
cd "$phase"
Rscript --vanilla run.R "$phase"
