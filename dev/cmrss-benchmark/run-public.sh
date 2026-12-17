#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
scripts=dev/cmrss-benchmark
folder=$(mktemp -d "$PWD/public-runs-XXXXXXXX")
echo "$folder"
Rscript --vanilla "$scripts/test-public.R"

# Run serially. Each method runs first, second and third once.
run_seed() {
  seed=$1
  shift
  for engine in "$@"; do
    echo "Starting $engine with seed $seed"
    Rscript --vanilla "$scripts/public-worker.R" "$engine" "$seed" "$folder"
  done
}
run_seed 601 native matrix direct
run_seed 602 matrix direct native
run_seed 603 direct native matrix
Rscript --vanilla "$scripts/verify-public.R" "$folder"
echo finished
