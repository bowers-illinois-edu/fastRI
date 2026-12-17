# Choosing several units from one random integer

We compared fastRI at ca7752a with two private builds of
`cpp_smaller`. We reused the conversion from
[Brackett-Rozinsky and Lemire](../../docs/sparse-sampling.md).
For `greedy` we chose the largest group that fits in 30 bits.
For `planned` we minimized the expected number of calls to
`unif_rand()` under independent uniform inputs. We kept R's
Rejection method for single choices and for the 30 random bits.
See [the example with four treated](../../docs/grouped-draws.md).

## Reproduce the comparison

From the fastRI repository in Bash or zsh we used R 4.6.2 with
testthat, digest, Python 3 and a C++ compiler. On Koelsch we used
mambaR461 and exported PKG_CXXFLAGS=-O2. We set FASTRI_HOST to
`koelsch` there and `laptop` locally.

```sh
set -eo pipefail
t=$(mktemp -d)
git archive --prefix=fastRI/ ca7752a DESCRIPTION NAMESPACE LICENSE R man src |
  tar -xf - -C "$t"
mkdir "$t/group"
cp dev/grouped-draws/{*.R,*.cpp,*.h,*.py,check.sh} "$t/group/"
cp dev/sparse-sampling/{sparse.h,probe.R,test-maps.R} "$t/group/"
cp dev/sparse-sampling/probe.cpp "$t/group/original-probe.cpp"
cd "$t/group"
sh check.sh >check.log 2>&1
# Before running, export FASTRI_HOST=laptop or FASTRI_HOST=koelsch.
: "${FASTRI_HOST:?Choose laptop or koelsch}"
export FASTRI_HOST
python3 run.py >run.log 2>&1
tail -1 run.log
Rscript --vanilla export.R
Rscript --vanilla test-precision.R precise.csv
```

We saved each precise.csv under the machine name. With both
files beside the compiled probe in the group directory we ran

```sh
Rscript --vanilla test-precision.R laptop.csv koelsch.csv
Rscript --vanilla report.R laptop.csv koelsch.csv
```

## What we timed

We adapted the [earlier benchmark](../sparse-sampling/README.md).
For each method, design, draw count, task and seed we started a
fresh R process with one numerical thread. We rotated method order
across seeds. We warmed up each process with three short calls.
For short timings we repeated the same seed. In each CSV row
`elapsed` is the mean seconds per call. The CPU time includes
resetting the seed. Peak memory in MiB covers the process including
warmup. In summary.csv we give medians across the three seeds.
Ratios divide baseline time by the alternative time. Wins count
seeds where the alternative took less time.

We either returned labels in batches of 100 or computed a rank
test from twice the midranks of outcomes recorded on an 11-point
scale. We computed the scores before timing. We included the
observed sum, drawing and scoring all assignments, and computing
the inclusive upper-tail p-value with the observed assignment
added once. Both timings include planning the groups once per
batch. For rank sums we used one batch.

In separate copies we counted restorations and refills of the
list of units. We removed those counters for timing. We checked
the group choices against every partition of up to ten choices
at selected sizes. We also counted every accepted input for a
small example and checked seeded assignments against independent
R calculations.

After timing we replayed each final repetition in another process.
We checked every stratum count and the final random state. For
the rank test we compared every sum with a cross product of
replayed labels and scores. We checked ties, tail probabilities
and the ordered labels across machines for each method separately.
Different methods can give different assignments from the same seed.

## Saving p-values

In two comparisons R printed a different last digit on the two
computers. On the laptop even some values printed with 17 digits
changed when we read them back. We recovered every probability
from the original RDS files. We kept the first decimal text in
`p_printed`. We used hexadecimal notation for `p` and `p_hex`
so that R could read the exact value back. We compared both fields
with the stored number and with (hits + 1) / (B + 1). In R we
read `p` as numeric and `p_hex` as text in the precision check.

## Checking the public sampler

With fastRI 0.0.0.9007 installed, we ran the following commands
from the repository root. The second command uses the directory
from the comparison above, including its measured RDS files.

```sh
python3 dev/grouped-draws/check-package.py
Rscript --vanilla dev/grouped-draws/replay-package.R "$t/group"
```

We counted calls to the planner in a temporary build. On each
computer we reproduced all 363,000 sums for `cpp_smaller` and all
363,000 for `cpp_grouped`. We also matched R's final random state
for each run.
