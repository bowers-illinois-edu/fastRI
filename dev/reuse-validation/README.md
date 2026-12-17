# Checking the 2% rule on new stratum sizes

We timed three builds of fastRI 0.0.0.9006 with R 4.6.2 on the laptop
and Koelsch. All three use `sample_rank_sums()` with `cpp_smaller`.

- **baseline** rebuilds the list of unit numbers before every partial
  shuffle. We used the public sources.
- **reuse** restores the positions changed by each partial shuffle.
  We used the [earlier private comparison](../reuse-units/).
- **rule** restores the changed positions only for rank sums with at
  least 2,048 units and a positive treated count at most 2% of the
  stratum size. We chose 2,048 to define a large stratum for this
  experiment. We compared whole numbers by multiplying the number
  treated by 50 before comparing with the size. For example, with
  4,096 units we reuse at 81 treated but rebuild at 82.

We allocate a separate list for strata where we rebuild because the
partial shuffle leaves unit numbers out of order. Within each kind
of stratum we need space for only the widest one. In the alternate
design we need 5,000 integers for reuse and 2,500 for rebuilding.
This adds 2,500 integers to the 5,000 in the baseline. We did not
measure peak process memory here.

## Design

We tested five allocations at each of four stratum sizes we had
not used in the [earlier timing study](../reuse-switch/). We used
the largest whole count at or below 2% plus the two adjacent
counts. We also tested 0.5% and 4% rounded down. For the
mixed designs we interleaved the strata in the original unit order.

| Study | Stratum sizes | Treated counts |
|---|---|---|
| sparse | 2500, 4096, 5000 | 12, 20, 25 |
| edge | 2500, 4096, 5000 | 50, 81, 100 |
| alternate | 5000, 2500, 4096, 2500 | 10, 51, 81, 2490 |
| mixed | 2, 2500, 57, 4096, 2500, 56, 5000, 3 | 1, 12, 28, 40, 1000, 21, 25, 0 |
| none | 1000, 2500, 4096, 5000 | 2, 51, 4095, 5000 |

The none study includes a small stratum, a count just above 2%,
a treated majority and an entirely treated stratum. In this study
the rule always uses the public procedure. Time differences there
cannot reflect a benefit from reuse.

## Running the experiment

We started at the package root in Bash or zsh with Python 3,
a C++ compiler, R, testthat and digest. On Koelsch we activated
mambaR461 and exported `PKG_CXXFLAGS=-O2` before compiling.
We copied the same input files to both machines.

```sh
set -eo pipefail
t=$(mktemp -d)
mkdir "$t/fastRI" "$t/experiment" "$t/validation"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp |
  tar -xf - -C "$t/fastRI"
# Restore the pre-optimization sampler in the scratch copy only.
patch -d "$t/fastRI" -p1 < dev/reuse-units/baseline.patch
cp dev/reuse-units/{private.py,check.sh,reuse_pool.h,probe.cpp,test-pool.R,test-streams.R} "$t/experiment"
cp dev/reuse-validation/{*.R,*.sh,probe.cpp,conditional.py} dev/reuse-switch/{decision.R,start.sh} "$t/validation"
(cd "$t/experiment" && sh check.sh >check.log 2>&1)
cd "$t/validation"
sh check.sh >check.log 2>&1
sh start.sh >run.log 2>&1
grep '^finished' run.log
```

In probe.cpp we compile the private sampler with printing enabled
to check exactly which strata use restoration. The timed library
does not include those print calls. We compare the ordered labels,
sums and subsequent random draws with the public version. We
also check a wider ordinary stratum between two eligible ones.

## Interpreting the files

We use the earlier outcome generator, rank scores, inclusive upper
tail and correction for the observed assignment. We use fresh seeds
941 through 944 for 1,000 draws and 945 through 948 for 10,000.
Each build has its own R session. One process works at a time.
Every pair of builds runs in both orders twice per design and
draw count. Each measured call includes the observed sum, draws,
sums, ties and p-value. We exclude the initial calculation of
twice the midranks and the subsequent replay.

In each build we replay the seed outside the timed interval.
We check treatment counts in every stratum and compare every
sum in the final timed repetition against the score cross product.
We compare ordered replay checksums, random states, ties, hits
and the exact p-value in hexadecimal across machines and builds.

We copy results.csv from each machine to laptop.csv or koelsch.csv
in dev/reuse-validation. We also copy the two laptop repeats described
below before running `Rscript --vanilla report.R` in that directory.
In summary.csv we report median seconds over the four seeds.
The both column requires the rule to reduce the baseline median
by at least 5% and beat the baseline on three or four paired seeds
on each machine. The always column uses the same comparison for
unconditional reuse against baseline. For the direct comparison
of the rule with unconditional reuse we report wins and the same
criterion separately on each computer.

## Laptop repeat

The short run of the none design took over twice as long with
the baseline as with the rule. The test trace confirmed that
the rule never used restoration in that design. We repeated all
25 laptop designs in fresh sessions for each draw count. We kept
the original measurements as our primary results. We kept the
seeds and timing order fixed, so these repetitions do not add
independent assignments.

We saved the commands for both laptop repeats in `repeat.sh`.
We run `sh repeat.sh` from the scratch validation directory
after the main run. We copied repeat-laptop.csv and
repeat10-laptop.csv to this directory. The script checks that
only the elapsed times can change. In sensitivity.csv we compare
each laptop repeat with the original Koelsch timings using the
same criteria as in summary.csv.

## Checking the package implementation

From the package root we run `sh dev/reuse-validation/test-package.sh`
to trace the strata where fastRI restores the list and to check all
ordered selections of three units from six. We compile a temporary
copy so that the installed library prints nothing.

We also compared the optimized package build on the laptop with
the original 200 runs in laptop.csv. We regenerated each sequence
of rank sums. We checked the sums and the final R random state
against the saved checksums. We also checked ties, upper-tail counts
and the exact p-values. The following commands repeat this comparison
from the package root.

```sh
set -e
t=$(mktemp -d)
mkdir "$t/library" "$t/package"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp | tar -xf - -C "$t/package"
R CMD INSTALL --preclean --no-multiarch -l "$t/library" "$t/package" > "$t/install.log" 2>&1 || { tail -25 "$t/install.log"; exit 1; }
cd dev/reuse-validation
R_LIBS="$t/library" Rscript --vanilla - <<'RS'
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
source("worker.R")
source("designs.R")
cases <- studies()
old <- subset(read.csv("laptop.csv",colClasses=c(hexadecimal="character")),build == "baseline")
stopifnot(nrow(old)==200)
RNGkind("Mersenne-Twister","Inversion","Rejection")
for(i in seq_len(nrow(old))) {
  row <- old[i, ]
  a <- make_study(cases[[row$id]])
  set.seed(row$seed)
  current <- measure(a, row$B)
  stopifnot(identical(hash(.Random.seed),row$rng), identical(hash(current$sums),row$sums),
            identical(current$hits,row$hits),identical(current$ties,row$ties),
            identical(sprintf("%a",current$p),row$hexadecimal))
}
print(aggregate(B~build,old,sum))
RS
```
