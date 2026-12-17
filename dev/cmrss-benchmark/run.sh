#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla dev/cmrss-benchmark/test.R
mkdir runs
# Run each seed with all three settings, at most three processes at once.
for seed in 601 602 603; do
  echo "native 1000 $seed"
  echo "fastperm 2000 $seed"
  echo "fastperm 20000 $seed"
done | xargs -n 3 -P 3 Rscript --vanilla dev/cmrss-benchmark/worker.R
head -1 runs/native-1000-601.csv > results.csv
tail -q -n+2 runs/*.csv >> results.csv
echo finished
