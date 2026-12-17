#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla dev/riqite-benchmark/test.R
mkdir runs
# Run the three alternatives side by side. At the largest size, keep
# at most one full assignment matrix job running at any time.
for draws in 10000 100000 1000000; do
  for seed in 701 702 703; do
    printf '%s\n' native split fastperm | xargs -P 3 -I METHOD Rscript --vanilla dev/riqite-benchmark/worker.R METHOD "$draws" "$seed"
    echo "completed $draws $seed"
  done
done
head -1 runs/native-10000-701.csv > results.csv
tail -q -n+2 runs/*.csv >> results.csv
echo finished
