# Choosing storage before computing an exact tail

We would keep fastRI's current settings. In 22 validation cases,
adding score gaps to array size never changed which storage we
used. In a separate comparison with larger gaps we sometimes saved
time by using a map. We have too little evidence to choose a
general cutoff.

## The difference that array size missed

We randomized one person in each of 20 pairs. In both trials
we needed space for the same range of possible sums. The differences
within pairs determined which sums we could reach. We kept only the sums for which some
completions could still reach the observation and others could
fall short.

In the first trial the differences in ten pairs were 1, 2, 4, 8,
16, 32, 64, 128, 256 and 15,872. In the second we used 1,637,
eight copies of 1,638 and 1,642. We repeated each list once.
Each half sums to 16,383. We observed the higher score in
the first ten pairs and the lower score in the last ten.
We used zero for each lower score.

The largest sum was 32,766. The smaller array needed 16,384
columns for distances from 0 through 16,383. For each array we
needed two rows, one for each possible number treated so far
in the current pair. We used two arrays. Together they required
4 x 16,384 = 65,536 entries in either trial. Yet in the first
trial we needed to track as many as 2,044 combinations of sum
and treated count at once. In the second we needed at most 94.

With the 2 MiB budget, the size rule chose full arrays for both.
The combined rule chose the map in the second trial. We report
median milliseconds for the inclusive upper tail over six rounds.

| Computer | Pair differences | p-value | Size only | Size and gaps |
|---|---|---:|---:|---:|
| Laptop | Varied | 0.50049 | 0.316 | 0.320 |
| Laptop | Nearly equal | 0.52455 | 0.280 | 0.086 |
| Koelsch | Varied | 0.50049 | 4.677 | 4.691 |
| Koelsch | Nearly equal | 0.52455 | 4.771 | 0.739 |

We designed these cases after seeing the validation results.
The trials differ in both their gaps and how often assignments
give the same sum. They show that array size alone can miss a
difference. We cannot attribute the savings to the median gap
alone.

## What we used to make the choice

We adapted the [exact tail comparison](../exact-switch/README.md).
We first [removed common spacing](../exact-spacing/README.md).
Within each block with varying treatment and scores we sorted
the scores and took the positive differences between adjacent
scores. We pooled these differences across blocks. We used the
lower of the two middle values for an even number of differences.

We calculated the bytes required for two full arrays and for
two smaller arrays. A smaller array covers only the distance
from the observed sum to the maximum. For a full array we
include the entire range of partial sums. We checked the
budget before allocating either layout.

We chose thresholds using 18 training cases at 16 MiB. We
compared median times for the map, full arrays and smaller
arrays. For each candidate rule we used the measured time of
the method it would choose in each case. We minimized the
geometric mean of those times. We took the first setting in
the [prespecified grid](choose.R) in a tie.

Both computers gave the following choices.

- With size alone we used full arrays when they fit and required
  at most four times the space of the smaller arrays. Otherwise
  we used smaller arrays if they fit and the map if they did not.
- With gaps alone we used the map for a median gap of at least
  256. Otherwise we used smaller arrays if they fit.
- With both predictors we used the map when the median gap
  reached 256 and the smaller arrays needed at least 65,536
  entries in total. That is 524,288 bytes on the laptop and
  1,048,576 on Koelsch. Otherwise we followed the size rule.

We found [60 tied settings on the laptop and 63 on Koelsch](ties.csv)
for the combined rule. Across all tied settings the choice could differ
for three of the 22 validation cases. We kept the original
choice. We would test more intermediate gaps and array sizes
before using either threshold in fastRI.

## Validation and separate follow-up

We saved the thresholds before timing the 22 validation cases.
We measured all three direct methods and all three rules. We
included score reduction, predictor calculation when needed,
storage selection and the probability calculation. We rotated
the six methods so each occupied each position once. We
alternated the order of the two budgets. If a requested direct
array did not fit, we used the map.

For each case we divided the median time under the combined
rule by the median under the size rule. We give the geometric
mean of these ratios. Below one means the combined rule took
less time. The last column counts changes in storage.

| Cases | Budget | Computer | Time ratio | Changes |
|---|---|---|---:|---:|
| Validation | 2 MiB | Laptop | 0.999 | 0 of 22 |
| Validation | 2 MiB | Koelsch | 1.009 | 0 of 22 |
| Validation | 16 MiB | Laptop | 1.009 | 0 of 22 |
| Validation | 16 MiB | Koelsch | 0.998 | 0 of 22 |
| Follow-up | 2 MiB | Laptop | 0.784 | 3 of 14 |
| Follow-up | 2 MiB | Koelsch | 0.796 | 2 of 14 |
| Follow-up | 16 MiB | Laptop | 0.735 | 3 of 14 |
| Follow-up | 16 MiB | Koelsch | 0.618 | 3 of 14 |

In the validation cases, the combined rule took 0.6% to 1.7%
longer than simply using smaller arrays whenever they fit.
Other jobs were running on Koelsch. We would not read much
into small timing differences on either machine.

The follow-up included the two paired trials above and twelve
cases in a new blocked trial. We kept the thresholds fixed.
We used six steps from 4 to 2,048 and added one to the lowest
score in each block to prevent a common divisor from removing
the step. We timed a sum near the maximum and one near p = 0.05.
At 16 MiB the two rules differed near 0.05 at steps 1,024 and
2,048. At 2 MiB on Koelsch both rules required the map at
step 2,048 near p = 0.05 because even the smaller arrays exceeded
the budget. Near the maximum both used smaller arrays requiring
262,144 bytes.

See [medians.csv](medians.csv) for seconds per call in each case
and [summary.csv](summary.csv) for ratios to the other methods.
We kept all follow-up results separate from the original validation.

## Reproduction

These commands use the original full arrays. We can
[prepare a temporary copy](../array-layout/REPRODUCE.md#preparing-the-original-full-arrays)
before running them with the current checkout.

We used R 4.6.2, fastRI 0.0.0.9007, testthat, Python 3 and C++17
or later. We used mambaR461 and PKG_CXXFLAGS=-O2 on Koelsch.
We started from the repository root with fastRI installed.
We set host to koelsch on the second computer.

```sh
set -eo pipefail
host=laptop
root="$PWD"
work=$(mktemp -d)
cp dev/exact-spacing/spacing.{R,cpp} dev/exact-switch/{prepare.py,narrow.h} "$work/"
cp dev/gaps/*.{R,h,py} "$work/"
cd "$work"
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 generate.py "$root"
R CMD SHLIB spacing.cpp
R CMD SHLIB trial.cpp
Rscript --vanilla test-predict.R
Rscript --vanilla test-study.R
Rscript --vanilla test-results.R
Rscript --vanilla time.R "$host"
Rscript --vanilla test-timing.R "$host"
Rscript --vanilla test-stress.R
Rscript --vanilla time-stress.R "$host"
Rscript --vanilla test-timing.R "$host" stress
```

We kept the four CSV files from each computer here. With both
sets present, `Rscript --vanilla report.R` recreates the summaries.
The [designs](cases.R) include 64 and 100 people for training,
then 72, 88 and 108 for validation. For each size we used sums
1, 32 and 128 below the maximum rank sum and one near p = 0.05.
We also used unequal blocks with four sets of scores at two
observations and pairs with two sets of differences. We checked
rank probabilities with `pwilcox()` and enumerated all assignments
in the blocked and paired examples. The largest relative error
against the reference in the timed runs was below 1e-14.
