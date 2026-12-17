# Testing a 3/8 starting probability

We used a private build of fastRI 0.0.0.9006. The [patch](eighths.patch)
changes `cpp_auto` only for exactly 40% or 60% treated in strata above
56 units. To test every possible treated subset, we made one exception
for strata of five. We left the package sources outside this experiment
unchanged. See [the comparison](../../../docs/three-eighths.md).

## Reproduction

We used R 4.6.2, testthat 3.3.2, libcoin 1.0-13, Python 3, patch and
the R build tools on macOS and Linux. On Koelsch we used mambaR461.
We used the same source archive on both machines. We compared all
files in R and src with the working tree before building.

From the fastRI root we can build a fresh archive for this experiment.
For the original runs we copied the laptop archive to Koelsch in
place of running the build command there.

```sh
set -eu
root="$PWD"
work=$(mktemp -d)
cd "$work"
# Restore the R and C++ files from before cpp_rule in a temporary copy.
mkdir original
tar --exclude='*.o' --exclude='*.so' --exclude='sampler_choice.h' \
    -cf - -C "$root" DESCRIPTION NAMESPACE LICENSE R src man .Rbuildignore |
  tar -xf - -C original
(cd original && patch -p1 < "$root/dev/storage-and-draws/restore-9006.patch")
R CMD build original
base="$root/dev/storage-and-draws"
cp "$base"/{sampling.R,test-labels.R,test-three-bits.R} .
cp "$base"/three-eighths/{build.sh,eighths.patch,test-start.R,test-unchanged.R,run.py} .
sh build.sh > build.log 2>&1
python3 run.py > timing.log 2>&1
tail -7 timing.log
echo "$work"
```

These commands use brace expansion in Bash or zsh. We saved each
`times.csv` here as [laptop.csv](laptop.csv) or [koelsch.csv](koelsch.csv).
We saved each timing.log as laptop-replay.txt or koelsch-replay.txt.
In this directory `Rscript --vanilla summarize.R` checks both files
against one another and against the previous study in the parent
directory. It writes [summary.csv](summary.csv).

## What we tested

Two agents reviewed [the tests](test-start.R) before implementation.
We adapted the [fair-label tests](../../smaller-group/near-balance/test-unequal.R)
and the [five-unit calculation](../test-three-bits.R). We assigned
each of the 32 initial labelings its probability under three fair
bits per unit. We crossed those starts with all 120 orders in which
we could first visit the units. We used seed 938 to find an example
from C++ for each start and sequence of switches. We used the exact
probabilities to weight the examples.

We checked the same C++ routine at 60, 65, 100 and 10,000 units.
We checked separate draws in interleaved strata, the order of
assignments across batches and the random state after each call.
We also checked sums near the largest consecutive integer R can
represent. Subtracting the control sum from the rounded total would
lose a tie in both designs.

In [test-unchanged.R](test-unchanged.R) we saved the draws and random
states from the current build. We checked the private build against
those results at neighboring fractions, in small blocks and with the
three other C++ sampling options. We ran [test-labels.R](../test-labels.R)
on both builds. We checked differences of variances against R's
`var()` but did not time that test.

## What we timed

We reused [the earlier driver](../sampling.R) with 10,000 units,
seeds 901 through 903 and both 1,000 and 10,000 draws. We timed
40% treated, 60% treated and [mixed strata](../README.md#sampled-assignments).
Only 20 of the 140 strata in the mixed design used the new method.
In each of those 20 strata we treated 40 of 100 units.

We timed three requests separately for each build. We returned
labels in batches of 100, returned just the treated sums or computed
the whole upper-tail test. For libcoin we timed the whole test using
individual rows. We included moments and extraction of simulated
sums. Both tests counted ties and added the observed assignment once.
We rotated the order of the three full tests across designs. Each
process ran both draw counts and all three seeds for one method
and design. A change in machine load between processes could affect
small timing differences. The peak resident memory includes the entire R process.

For seed 901 we regenerated all 10,000 assignment columns in separate
processes for each design and build. We checked stratum counts and
matched the ordered sums and final random state with the timed runs.
We compared the ordered sums and random states for each method
across machines. We compared the two fastRI requests for sums with
and without computing the p-value. Different assignments can give
equal sums for tied scores.
