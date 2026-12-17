# How far above 2% does restoring the list save time?

We compared fastRI at local commit `0cc9de1`
with a temporary copy. In `src/reuse_pool.h` we replaced
`50LL * k <= n` with `25LL * k <= n`, where `k` is the treated
count and `n` is the stratum size. Both builds require at least
2,048 units. We called `sample_rank_sums()` with `cpp_smaller`.

## Reproduce the experiment

We used R 4.6.2 on the laptop and Koelsch with testthat, digest,
a C++ compiler and the R build tools. On Koelsch we activated
`mambaR461` and exported `PKG_CXXFLAGS=-O2`. From the package root
in Bash or zsh we prepared identical inputs on each host.

```sh
set -eo pipefail
t=$(mktemp -d)
git archive --prefix=fastRI/ 0cc9de1 DESCRIPTION NAMESPACE LICENSE R man src |
  tar -xf - -C "$t"
mkdir "$t/range"
cp dev/reuse-range/{*.R,check.sh} dev/reuse-switch/{decision.R,start.sh} \
  dev/reuse-validation/{probe.cpp,worker.R} "$t/range/"
cd "$t/range"
sh check.sh >check.log 2>&1
sh start.sh >run.log 2>&1
grep '^finished' run.log
```

In `check.sh` we install both builds in separate directories.
We compile separate copies that print the size and treated count
whenever fastRI restores the list. We use those copies only for
testing. For each timed build, we check the selected units at
123 of 4,096 by giving every group of 32 units a separate score
column. Within a column, each unit gets a different power of two.
The sum uniquely identifies the treated set.

## What we timed

For each size we generated outcomes from the integers 1 through
11 with replacement at seed 63. We used twice the midranks as
scores. We treated the first `m` units in the observed assignment.
We timed the observed sum, draws, treated sums and calculation
of the inclusive upper-tail p-value. We added one to the number
of draws at or above the observation and one to the denominator.
We excluded the initial ranks, warmup, garbage collection before
the call and subsequent verification.

We started two fresh R sessions per round and timed one at a time.
We randomized design order in each round. We alternated which
build ran first across the four seeds for each design. We used
seeds 961 through 964 for 1,000 assignments, 965 through 968
for the first 10,000 and 969 through 972 for the second 10,000.
For a short call we repeated the same seed enough times to draw
at least 1.2 million treated units in total. We recorded mean
seconds per call for that seed. We checked every repetition.
We checked each sum by drawing a fresh subset with `sample.int()`
using the same sequence of random numbers. We compared the final
random states, ties and p-values too.

Each complete pair occupies two rows of results.csv. To resume
after a complete pair on the same host, we can run `sh start.sh`
in the same directory. The driver checks the builds and seeds.

## Read the results

We copied results.csv to laptop.csv or koelsch.csv in this directory.
Here we run `Rscript --vanilla report.R` to check the results against
each other and recreate three tables.

- In comparisons.csv we report median seconds across four seeds
  for the 2% and 4% builds in `two` and `four`. A positive `saved`
  gives the percent reduction from the 2% time. We require at
  least 5% lower median time and a shorter time in at least three
  paired runs for a gain. We reverse the comparison for a loss.
- In counts.csv we report savings for both rounds of 10,000
  draws on each machine. We flag a gain or loss at a count where
  both versions use the same method.
- In limits.csv we withhold a recommendation for any size with a
  flagged count. Otherwise we stop at the first tested count that
  misses our criterion in any of the four long comparisons. We
  include later successes in `all_wins`. We use the short run
  only for comparison with previous studies.

## Checking the 2.5% package cutoff

For the current package we compare every sequence of rank sums
with the saved results from the 2% build on the laptop. We also
check the mixed designs in the earlier validation. We use the
same seeds, outcomes and R settings in both studies. These
commands run from the package root in Bash or zsh.

```sh
sh dev/reuse-validation/test-package.sh
set -e
t=$(mktemp -d)
mkdir "$t/package" "$t/library"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp | tar -xf - -C "$t/package"
R CMD INSTALL --preclean --no-multiarch -l "$t/library" "$t/package" > "$t/install.log" 2>&1 || { tail -20 "$t/install.log"; exit 1; }
R_LIBS="$t/library" Rscript --vanilla - <<'RS'
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
source("dev/reuse-validation/worker.R")
source("dev/reuse-validation/designs.R")
cases <- studies()
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
for (study in c("reuse-range", "reuse-validation")) {
  previous <- read.csv(file.path("dev", study, "laptop.csv"),
                       colClasses = c(hexadecimal = "character"))
  if (study == "reuse-range") {
    old <- subset(previous, build == "two")
    stopifnot(nrow(old) == 528L)
  } else {
    old <- subset(previous, build == "rule")
    stopifnot(nrow(old) == 200L)
  }
  for (i in seq_len(nrow(old))) {
    row <- old[i, ]
    layout <- if (study == "reuse-range") {
      list(widths = row$n, counts = row$m)
    } else {
      cases[[row$id]]
    }
    a <- make_study(layout)
    set.seed(row$seed)
    current <- measure(a, row$B)
    stopifnot(identical(hash(.Random.seed), row$rng),
              identical(hash(current$sums), row$sums),
              identical(current$hits, row$hits), identical(current$ties, row$ties),
              identical(sprintf("%a", current$p), row$hexadecimal))
  }
  cat(study, "verified", nrow(old), "runs and", sum(old$B), "rank sums\n")
}
RS
```
