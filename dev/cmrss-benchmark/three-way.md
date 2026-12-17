# Reproducing the three CMRSS timings

We used R 4.6.2 on macOS and Linux with fastRI 0.0.0.9005, CMRSS
0.2.25 at `d9299ff67da01c138a9dd6560d9510af22c94d0f` and RIQITE
1.0.2 at `9fb3074c022c9937b2207caf4ced769e716065ee`. We installed
CMRSS in a temporary library on each machine. We used the compiled
libraries from the [treated order comparison](README.md) and ran the
same six test files again. The following commands assume those package
versions are available to R, including gmp and testthat.

## Setup

From the fastRI root we used one thread per process. To rebuild the
two libraries from scratch, we can use the following commands with
`CMRSS_CRE_SOURCE` set to the absolute path to the corresponding
CMRSS source file `R/CMRSS_CRE.R`.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
export work
echo "$work"
cp dev/cmrss-benchmark/{whole-tail,joint-observed}.cpp "$work/"
(cd "$work" && R CMD SHLIB whole-tail.cpp && R CMD SHLIB joint-observed.cpp)
export WHOLE_TAIL_LIB="$work/whole-tail.so"
export JOINT_OBSERVED_LIB="$work/joint-observed.so"
for test in public endpoints shared-ranks whole-tail joint-observed treated-order; do
  Rscript --vanilla dev/cmrss-benchmark/test-"$test".R
done
```

## Full analysis

We used the existing `public-worker.R` calculations. We selected the
lines before and after the Linux-only memory reading with `sed`.
This leaves `peak_mib` empty in each worker CSV. We measured peak
resident memory for the entire process with `/usr/bin/time`, including
startup and saving results. We divided bytes by 1048576 on macOS and
KiB by 1024 on Linux to get MiB. On both machines we used R's
`elapsed` column for the time to run the combined test and find the
limits. This excludes startup, compilation and saving results.

Each line below represents one fresh R process. `native` calls
`CMRSS::cmrss()` unchanged. `direct` uses the fastRI sampler and
the benchmark's adapter for whole-number scores. `direct` with
`reuse-order` also applies all five changes in the
[integration proposal](../../docs/cmrss-integration.md).

```sh
case "$(uname)" in
  Darwin) time_flag=-l ;;
  Linux) time_flag=-v ;;
esac
while read -r seed engine option; do
  label=${option:-$engine}
  sed -n '1,/^peak <- NA_real_/p; /^fit <- out/,$p' dev/cmrss-benchmark/public-worker.R |
    /usr/bin/time "$time_flag" Rscript --vanilla - "$engine" "$seed" "$work" ${option:+"$option"} 2>"$work/$seed-$label.log"
  grep -i "maximum resident" "$work/$seed-$label.log"
done <<'RUNS'
601 native
601 direct
601 direct reuse-order
602 direct
602 direct reuse-order
602 native
603 direct reuse-order
603 native
603 direct
RUNS
for seed in 601 602 603; do
  cmp "$work/$seed-direct.rds" "$work/$seed-reuse-order.rds"
done
```

## Time to build the null distributions

We timed the four calls again outside the analysis in fresh processes.
For this balanced experiment both treatment labelings use 250 treated
units. We include score preparation, sampling, summing and sorting.
We check that each sampler leaves R's random number generator in
the same state as its own full analysis.

```sh
while read -r seed engine; do
  Rscript --vanilla -e '
source("dev/cmrss-benchmark/public.R")
stopifnot(requireNamespace("CMRSS"), requireNamespace("RIQITE"))
methods_used <- lapply(c(2, 6, 10, 30), function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
args <- commandArgs(TRUE)
seed <- as.integer(args[1])
engine <- args[2]
path <- file.path(Sys.getenv("work"), paste0(seed, "-", engine, ".rds"))
set.seed(seed)
if (engine == "native") {
  elapsed <- system.time(nulls <- replicate(4,
    CMRSS:::null_stats_cre(500L, 250L, methods_used, 10000L),
    simplify = FALSE))
} else {
  elapsed <- system.time(nulls <- replicate(4,
    public_null(500L, 250L, methods_used, 10000L, engine = "direct"),
    simplify = FALSE))
}
stopifnot(identical(.Random.seed, readRDS(path)$state))
cat(seed, engine, elapsed[["elapsed"]], "\n")
' "$seed" "$engine"
done <<'RUNS'
601 native
601 direct
602 direct
602 native
603 native
603 direct
RUNS
```

## Reading the saved results

We compared the lower limits for the 475th effect and checked for
changes between finite and unbounded limits with these commands.

```sh
(cd "$work" && Rscript --vanilla -e '
for (s in 601:603) {
  a <- readRDS(paste0(s, "-native.rds"))$bounds
  b <- readRDS(paste0(s, "-direct.rds"))$bounds
  stopifnot(identical(a$k, b$k), identical(a$k, 1:500))
  print(c(s, a$lower[475], b$lower[475]))
  i <- is.finite(a$lower) != is.finite(b$lower)
  print(cbind(a[i, ], fastRI = b$lower[i]))
}')
```

We saved the full timings in `three-way-laptop.csv` and
`three-way-koelsch.csv`. The column `null_seconds` records the
separate timings. We timed the same fastRI calculation only once
per seed in this step, so we leave that column empty for the full
proposal. The column `position` gives the run order within seed.
We recorded the lower limit for the 475th effect in `lower_475`.
The column `md5` identifies each RDS file. We report
the [results](../../docs/cmrss-three-way.md) separately.
