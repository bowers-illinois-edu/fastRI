#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
saved=${1:?Supply the results directory from run-public.sh}
scripts=dev/cmrss-benchmark
comparison=${2:-endpoints}
case "$comparison" in
  endpoints) baseline=original; candidate=reuse ;;
  shared-ranks) baseline=separate; candidate=shared ;;
  *) echo "Expected endpoints or shared-ranks" >&2; exit 1 ;;
esac
folder=$(mktemp -d "$PWD/$comparison-runs-XXXXXXXX")
echo "$folder"
if [[ "$comparison" == "shared-ranks" ]]; then
  Rscript --vanilla "$scripts/test-shared-ranks.R"
fi
Rscript --vanilla "$scripts/test-endpoints.R"
Rscript --vanilla "$scripts/test-public.R"

# Compare both searches with the saved analysis, even if the two fresh
# analyses agree with one another. The RDS includes every limit and the
# state of the random number generator after all four calls.
run_pair() {
  seed=$1
  shift
  for search in "$@"; do
    echo "Starting $search with seed $seed"
    Rscript --vanilla "$scripts/public-worker.R" direct "$seed" "$folder" "$search"
    cmp "$saved/$seed-direct.rds" "$folder/$seed-$search.rds"
    echo "Matched $seed $search"
  done
}
run_pair 601 "$baseline" "$candidate"
run_pair 602 "$candidate" "$baseline"
run_pair 603 "$baseline" "$candidate"

head -n 1 "$folder/601-$baseline.csv" > "$folder/$comparison-koelsch.csv"
tail -q -n +2 "$folder"/60[123]-*.csv >> "$folder/$comparison-koelsch.csv"
echo finished
