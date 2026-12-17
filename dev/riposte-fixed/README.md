# Six riposte representations on identical fastRI assignments

We used fastRI ca7752a and riposte c6199d6 (0.0.0.9018). We
made two temporary copies of riposte's calculation in R. In both
we called fastRI with `cpp_smaller`. We compared two ways of
computing the same sums on the same assignments. We did not time
riposte's own assignment sampler.

- In `labels` we gave riposte's `riposte_over_draws()` a fastRI
  generator and kept its batched matrix multiplication.
- In `sums` we gave `sample_rank_sums()` all the columns of whole
  numbers that riposte uses to represent the six exact scores.
  We added the observed row first. We used riposte to reassemble
  the sums in both versions.

We used raw outcomes, ranks, mean distance, mean rank distance,
maximum distance and Huber's score. We kept riposte's exact
covariance, choice of scores for the quadratic, quadratic values
and two-sided minimum-p combination. We computed seven mid-p
values including the quadratic. For the final comparison we gave
ties full weight. We added the observed assignment once to either
1,000 or 10,000 random assignments.

## Reproduction

From fastRI with a sibling checkout of riposte we ran the following
commands in Bash or zsh. We used R 4.6.2 with gmp, testthat and
digest. On Koelsch we used mambaR461 with PKG_CXXFLAGS=-O2 and
set FASTRI_HOST to koelsch.

```sh
set -eo pipefail
t=$(mktemp -d)
git archive --prefix=fastRI/ ca7752a DESCRIPTION LICENSE NAMESPACE R man src |
  tar -xf - -C "$t"
git -C ../riposte archive --prefix=riposte/ c6199d6 DESCRIPTION LICENSE NAMESPACE R man |
  tar -xf - -C "$t"
cp dev/riposte-fixed/{*.R,run.py} "$t/"
cd "$t"
mkdir lib
export R_LIBS="$PWD/lib" TESTTHAT_EDITION=3
R CMD INSTALL -l lib fastRI
R CMD INSTALL -l lib riposte
# Before running, export FASTRI_HOST=laptop or FASTRI_HOST=koelsch.
: "${FASTRI_HOST:?Choose laptop or koelsch}"
export FASTRI_HOST
python3 run.py >run.log 2>&1
Rscript --vanilla test-median.R
```

We saved results.csv as laptop.csv or koelsch.csv. With both
files in one directory we ran

```sh
Rscript --vanilla report.R laptop.csv koelsch.csv
```

## Timing and verification

We drew outcomes once with seed 63 from the 301 hundredths
between -1.50 and 1.50. We treated 175 of 500 in the complete
design. In the mixed design we treated 1 of 2, 2 of 5, 4 of 7,
30 of 60, 63 of 70 and 5 of 356. In the larger study we treated
25 of 50 in each of 100 blocks.

We used one numerical thread and a fresh R process per measurement.
We alternated which method went first across seeds 901 through 904.
We kept riposte's limit of ten million entries per assignment
matrix. We used the same limit on draws per batch for direct sums.
We timed from reading recorded outcomes as fractions through the
combined p-value. We excluded formula handling and printing.
Process peak memory includes startup, a small warmup and saving
results. We checked the saved results in another process. We
summarized each time and peak memory by its median over seeds.

In test-fixed.R we also encoded the assignments as sums of powers
of two to recover every treated unit. We compared exact sums with
direct addition of fractions. We checked component probabilities
before taking logs and checked the combined p-value against
`riposte_minp()`. In test-results.R we compared the inputs,
signed sums, quadratic values, component probabilities, combined
p-values and final random states across methods and machines.

We tested the [median correction](test-median.R) separately.
We used riposte's original scores throughout the timing comparison.
