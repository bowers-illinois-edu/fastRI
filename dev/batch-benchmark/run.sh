#!/usr/bin/env bash
# Run from fastperm's root under Linux with a fresh runs directory.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir runs
Rscript --vanilla dev/batch-benchmark/test.R
Rscript --vanilla -e 'print(sessionInfo()); print(Sys.info()[c("nodename","machine")])' > runs/environment.txt
Rscript --vanilla -e '
set.seed(17)
grid <- lapply(10^(3:6), function(n) {
  cap <- 1e7 / n
  sizes <- unique(c(2^(0:floor(log2(cap))), cap, min(1000, cap)))
  expand.grid(n, sizes, c("draw", "direct", "whole"), 1:3)
})
jobs <- do.call(rbind, grid)
write.table(jobs[sample.int(nrow(jobs)), ], "runs/jobs", quote = FALSE,
            row.names = FALSE, col.names = FALSE)'
xargs -P 6 -n 4 Rscript --vanilla dev/batch-benchmark/worker.R < runs/jobs
head -1 "$(find runs -name "*.csv" | head -1)" > results.csv
tail -q -n+2 runs/*.csv >> results.csv
echo finished
