#!/usr/bin/env bash
# Follow the broad comparison with five fresh seeds for two fixed budgets.
# Run after run.sh in the same directory.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla -e '
set.seed(18)
g <- expand.grid(n = 10^(3:6), cap = c(1e6, 1e7),
                 method = c("direct", "whole"), trial = 4:8)
g[, 2] <- g[, 2] / g[, 1]
write.table(g[sample.int(nrow(g)), ], "confirm.jobs",
            quote = FALSE, row.names = FALSE, col.names = FALSE)'
xargs -P 4 -n 4 Rscript --vanilla dev/batch-benchmark/worker.R < confirm.jobs
head -1 results.csv > confirmation.csv
tail -q -n+2 runs/*-[4-8].csv >> confirmation.csv
echo finished
