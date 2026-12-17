# When does reusing the unit list save time?

We compare the public `cpp_smaller` in fastRI 0.0.0.9006 with
[the private version](../reuse-units/README.md) that restores
the unit numbers after each partial shuffle. We varied the
treated count within each of five stratum sizes. We kept the
statistic fixed at the treated rank sum.

## Reproduction

We used Bash or zsh, Python 3, R 4.6.2, testthat, digest, a C++
compiler and the R build tools. On Koelsch we activated mambaR461
and exported `PKG_CXXFLAGS=-O2`. We used the same source files on
both machines. Starting at the package root we ran the following
commands in fresh directories.

```sh
set -eo pipefail
t=$(mktemp -d)
mkdir "$t/fastRI" "$t/experiment" "$t/switch"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp |
  tar -xf - -C "$t/fastRI"
# Restore the pre-optimization sampler in the scratch copy only.
patch -d "$t/fastRI" -p1 < dev/reuse-units/baseline.patch
cp dev/reuse-units/{private.py,check.sh,reuse_pool.h,probe.cpp,test-pool.R,test-streams.R} "$t/experiment"
cp dev/reuse-switch/{*.R,*.sh} "$t/switch"
(cd "$t/experiment" && sh check.sh >check.log 2>&1)
cd "$t/switch"
sh test.sh >check.log 2>&1
sh start.sh >run.log 2>&1
grep '^finished' run.log
Rscript --vanilla check-p.R >probabilities.txt
```

If interrupted between complete pairs we can restart with
`sh start.sh` using the same binaries. Each build runs in its
own R session. We ask one session at a time to work. We set
numerical libraries to use one thread. We check the loaded
library paths and record a hash of each shared library.

## Designs and outcomes

In [designs.R](designs.R) we list 59 smaller group sizes across
strata of 57, 100, 820, 2,049 and 10,000 units. We treat the
smaller group in one study and the larger group in another.
All 118 studies use the partial shuffle. We excluded exactly
equal arms because fastRI uses a different algorithm there.

We draw outcomes with replacement from 1 through 11 after setting
the seed to 63. We compute twice the midranks before timing.
For the observed assignment we treat the first m units.
For each draw we hold m fixed. R uses Mersenne-Twister with
Rejection. We time two tasks.

- In labels we create the generator and return integer labels
  in batches of 100. We discard each matrix as we go.
- In test we compute the observed sum and the random sums
  using `sample_rank_sums()` for the latter. We compute an
  inclusive upper-tail p-value with the observed assignment
  added once. We make one C++ call for the whole set of draws.

We shuffle the study order once with seed 1103. At each count
we alternate which build goes first over four seeds. We time
labels first for two seeds and sums first for the other two.
We make a short warmup call and collect garbage before timing
each task. For short calls we repeat with the same seed
and average the seconds. We compare methods within each seed.
The repeated timings provide no additional independent draws.

## Checks and choice of method

For each build and seed we replay the assignments once outside
the two timings. In each batch we check the treatment counts
and compute a checksum of the ordered labels. For the final
timed repetition of the rank test we check every sum against
the cross product of the replayed labels and the scores. We
also check ties and the p-value. For both tasks we compare the
final random state with that of the replay. In test-worker.R
we independently reconstruct assignments with `sample.int()`.
In report.R we compare the checksums, p-values, ties and random
states across machines. We did not measure memory here because
the sessions persist across timings. The [previous comparison](../reuse-units/)
used separate processes to measure peaks.

We chose the rule in [test-designs.R](test-designs.R) before
timing. A 5% improvement is a practical choice for this study.
At each count we
require a median time with reuse at most 95% of the median with
the current method. We also require reuse to take less time
on at least three of four paired seeds. Both computers must
meet both conditions.

We start with one unit in the smaller group. We keep increasing
the count along the tested grid until one count misses the
criterion. We report the last count before that first miss.
Zero means we missed at one. We retain later wins in the tables
because we cannot assume that timing differences change steadily.

We choose a candidate with seeds 911 through 914 at 1,000 draws.
We evaluate that same choice at 10,000 draws with seeds 915
through 918. We also report the shorter of the two supported
ranges. We have no independent validation of any further
changes we might make after seeing the longer runs.

## Verifying decimal output

R on these computers can write different last digits in a CSV.
With 520 draws in the tail out of 1,000 we compute 521/1001.
On the laptop R wrote 0.52047952047952. On Koelsch R wrote
0.520479520479521. The binary values matched.

On each computer check-p.R computes every possible corrected
p-value for each draw count and compares the CSV entries with
that computer's own output from write.table. The two hashes per
draw count in probabilities.txt cover the numbers in memory and
the printed strings respectively. In report.R we compare the
first hashes and require identical upper-tail numerators and
denominators for each run. We retain the raw CSV entries.

## Files

We copy results.csv and probabilities.txt here from each machine.
We name the first files laptop.csv and koelsch.csv. We name
the second files p-laptop.txt and p-koelsch.txt. We then run `Rscript --vanilla report.R` in dev/reuse-switch.

- In comparisons.csv we give each set of four paired timings
  in summary form. Times are medians in seconds. The ratios
  divide current time by time with reuse. The min and max
  ratios use paired seeds. The use_reuse column records the
  original choice from 1,000 draws.
- In thresholds.csv, arm identifies the smaller group.
  The chosen column gives the proposed upper count at 1,000
  draws. The confirmed column gives the range supported at both
  draw counts. The later column lists any larger tested counts
  meeting the criterion at both draw counts.
