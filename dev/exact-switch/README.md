# How many sums do we need for one exact tail?

We timed two ways of saving space in fastRI's private exact test.
We started with a [common spacing](../../docs/exact-spacing.md)
for the scores in both comparisons. We left the package unchanged.

## When to switch from a map to arrays

In a map we keep only partial sums for which some completions
reach the observation and others fall short. We keep separate
entries for different numbers treated even when the sums agree.

We tried moving these entries to arrays once we had at least
16, 64, 256 or 1,024 entries. We finished processing all units
with the same score before deciding whether to move. We used
the same order for adding probabilities before and after the move.

We treated 64 of 128 people. At 32 rank points below the maximum,
we retained at most 110 entries. On Koelsch we took 1.04 ms with
the map. When we switched at 64 entries we took 8.54 ms. Near
p = 0.05 we retained up to 13,810 entries. In that case we took
213 ms with the map, 64 ms when we switched at 64 entries and
52 ms with arrays from the start. We did not find a single
threshold that we would use on both machines.

## How to reduce the number of columns

We can size the arrays before we know how many partial sums we
will need. Suppose the observed treated sum is 32 below the maximum.
We group the partial choices by how many people we have treated so
far in the current block. Within a group we can complete any two
choices with exactly the same remaining assignments.

Suppose one partial sum is 33 below the largest partial sum in
its group. If we could reach the observation with this choice,
we could substitute the largest partial sum and keep all remaining
choices. We would exceed the maximum by at least one. So we need
only the columns for distances 0 through 32. We keep 32 because
a tie at the observation belongs in the tail.

We compute the largest partial sum from the completed blocks
and the best scores already available in the current block.
When we finish a block we reset the treated count to zero and
keep the contribution of the completed block. We omit constant
contributions from the partial sums and keep them in the bounds
on the final sum. For the lower tail we reverse the score signs.

We still compare attainable sums directly with the observation.
R can round two different large distances to the same number.
When the distance exceeds the array budget, we use the map.

## Times for 64 of 128 treated

In the second comparison we timed all three methods together.
We show median milliseconds per call across six repetitions.
We rotated the order of the methods. We measured the common
score reduction and the probability calculation in each call.
Other jobs were running on Koelsch. Compare times within each
experiment on the same computer.

| Computer | Upper-tail p-value | Map | Full arrays | Smaller arrays |
|---|---:|---:|---:|---:|
| Laptop | 8.35e-38 | 0.036 | 0.060 | 0.035 |
| Laptop | 1.83e-33 | 0.101 | 0.091 | 0.051 |
| Laptop | 0.049888 | 87.686 | 6.321 | 6.899 |
| Koelsch | 8.35e-38 | 0.332 | 7.604 | 0.315 |
| Koelsch | 1.83e-33 | 1.049 | 8.502 | 0.556 |
| Koelsch | 0.049888 | 475.360 | 96.968 | 121.351 |

After reducing the scores to 0 through 127, the maximum is
64 + ... + 127 = 6,112. For p = 0.049888 the observation is
1,702 below that maximum. Each of two arrays has 65 rows. We
used 1,703 columns instead of 6,113. On the laptop each entry
took 8 bytes, so we used 2 x 65 x 1,703 x 8 = 1,771,120 bytes.
On Koelsch each entry took 16 bytes, so we used 3,542,240 bytes.

We allowed 16 MiB for the two arrays in both comparisons. With
fastRI's current 2 MiB budget only the smaller arrays on the
laptop would fit at this observation. We measured array capacity.
The map, including the entries still present during transfer,
uses additional memory.

## Unequal blocks and large gaps

We treated 1 of 2, 2 of 3, 2 of 5 and 4 of 6 people. We repeated
these four blocks once. Each set of four has 2 x 3 x 10 x 15 = 900
assignments. For all three sets of scores we checked the upper tail
against all 900 x 900 = 810,000 assignments. We used the maximum
sum and the largest attainable p-value at or below 0.05.

For consecutive ranks and for tied scores the three methods took
less than 0.06 ms on the laptop. With widely spaced scores the
map took less time at p = 33,405/810,000 = 0.04124. We used
1,000 times the rank within the block minus 3,000, then added
one to the lowest score in each block. We could no longer
divide the differences by 1,000. We kept at most 107 unresolved
combinations. With the smaller arrays we reserved 5 x 9,997 =
49,985 entries per array. With so few occupied entries the map
may save time even when the arrays fit.

| Computer | Map (ms) | Full arrays (ms) | Smaller arrays (ms) |
|---|---:|---:|---:|
| Laptop | 0.088 | 0.275 | 0.183 |
| Koelsch | 0.505 | 3.675 | 1.964 |

## Reproduction

These commands use the original full arrays. We can
[prepare a temporary copy](../array-layout/REPRODUCE.md#preparing-the-original-full-arrays)
before running them with the current checkout.

We used R 4.6.2, fastRI 0.0.0.9007, testthat, Python 3 and a
C++17 or newer compiler. On Koelsch we used mambaR461 and
exported PKG_CXXFLAGS=-O2. The following commands start in the
fastRI repository with the package installed. We set host to
koelsch on the second machine.

```sh
set -eo pipefail
host=laptop
root="$PWD"
work=$(mktemp -d)
cp dev/exact-spacing/spacing.{R,cpp} dev/exact-switch/*.{R,h,py} "$work/"
cd "$work"
python3 prepare.py "$root"
R CMD SHLIB spacing.cpp
R CMD SHLIB trial.cpp
Rscript --vanilla test-switch.R
Rscript --vanilla test-narrow.R
Rscript --vanilla time.R "$host" switch
Rscript --vanilla time.R "$host" narrow
Rscript --vanilla test-blocked.R
Rscript --vanilla time-blocked.R "$host"
```

We added the smaller arrays after timing the first comparison.
The scripts reproduce all three experiments. We kept the six CSV files
in this directory. Running `Rscript --vanilla report.R` here checks
the rank trials against R's Wilcoxon probabilities and recreates
[summary.csv](summary.csv). We computed each reference as the
inclusive lower tail at the distance below the maximum by symmetry.
The largest relative error across both rank comparisons was below
2e-14. We saved the medians for the unequal blocks in
[blocked-summary.csv](blocked-summary.csv).

We also enumerated small designs with tied scores, unequal treatment
fractions, constant blocks and unequal schools. For the schools we
compared exact tails of school totals with both tails computed from
the pupil scores under all 3 x 6 = 18 school assignments.

The starting method for discarding impossible completions comes from
[Mehta, Patel and Senchaudhuri](../../docs/assignment-lattice.md).
For the arrays we built on the [shift algorithm in coin](../../docs/codeberg.md).
We would next compare a rule based on how much space we need per
occupied entry with the fixed thresholds in the first experiment.
