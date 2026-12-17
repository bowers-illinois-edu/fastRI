#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla dev/block-benchmark/test.R
mkdir blocks
for width in 2 10 50; do
  for seed in 801 802 803; do
    printf '%s\n' CMRSS riposte RItools fastperm | xargs -P 4 -I METHOD Rscript --vanilla dev/block-benchmark/worker.R METHOD "$width" "$seed"
  done
done
head -1 blocks/CMRSS-2-801.csv > four-results.csv
tail -q -n+2 blocks/*.csv >> four-results.csv
echo finished
