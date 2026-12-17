set -eu
grep -q '^finished tests' build.log
test ! -e times.csv
export TESTTHAT_EDITION=3 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
sed -n '/^fingerprint <- function/,/^}/p; /^measure <- function/,/^}/p' ../run.R > measure.R
# Every build occupies each timing position once. Separate R processes
# prevent a registered symbol from referring to a different build.
for seed in 901 902 903; do
  case "$seed" in
    901) builds="baseline candidate switch" ;;
    902) builds="candidate switch baseline" ;;
    903) builds="switch baseline candidate" ;;
  esac
  for build in $builds; do
    Rscript --vanilla time.R "$build" "$seed"
  done
done
Rscript --vanilla test-times.R
echo "finished timings"
