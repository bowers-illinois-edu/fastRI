set -eu
grep -q '^finished tests' build.log
test ! -e times.csv
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Extract only the two existing functions from strata/run.R.
sed -n '/^fingerprint <- function/,/^}/p; /^measure <- function/,/^}/p' run.R > measure.R
for seed in 901 902 903; do
  builds="baseline candidate"
  if [ "$seed" = 902 ]; then
    builds="candidate baseline"
  fi
  for build in $builds; do
    Rscript --vanilla time.R "$build" "$seed"
  done
done
test "$(wc -l < times.csv)" -eq 133
echo "finished timings"
