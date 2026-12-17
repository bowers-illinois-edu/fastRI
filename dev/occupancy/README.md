# When to move partial sums from a map to arrays

We would keep the current package settings. Using the fraction
of occupied entries gave little speed advantage over using the
number of entries. With the smaller arrays we always switched
in the 18 validation cases at 16 MiB. Starting with those arrays
took less time overall.

## What we measured

We computed an inclusive upper-tail probability for a fixed sum
of whole-number scores. We first [removed common spacing](../../docs/exact-spacing.md).
We adapted the [earlier C++ code](../exact-switch/README.md).
We used [Mehta, Patel and Senchaudhuri's approach](../../docs/assignment-lattice.md)
to partial sums and [the shift algorithm in coin](../../docs/codeberg.md)
for storing them.

We grouped choices with the same partial sum and treated count.
We kept a group if some completions reached the observation and
others fell short. For each new score we finished all units tied
at that score before deciding whether to switch. We divided the
number of groups still in the map by the number of cells in one
candidate array. We reserved space for two arrays because we
read one while writing the next.

With a full array we allowed for all partial sums between the
extremes. With a smaller array we allowed for how far the
observation fell below the maximum. For example, one point below
the maximum we need only two columns per row. A choice two
points behind the best choice with the same count can never
catch up.

## How we chose the rules

We used 14 training cases. We treated 32 of 64 or 64 of 128 people.
For each design we used rank sums 1, 32 and 128 below the maximum
and one near p = 0.05. In the blocked trial we used two copies of four blocks.
We treated 1 of 2, 2 of 3, 2 of 5 and 4 of 6. We used consecutive ranks, tied scores and widely spaced
scores. For each set of scores we used the maximum sum and the
largest attainable upper-tail probability at or below 0.05.

We tried switching at 0.05%, 0.25%, 1% and 4% of one array.
We also tried 16, 64, 256 and 1,024 entries regardless of array
size. We timed ten methods including starting with arrays and
keeping the map throughout. Each method occupied each position
once in ten rounds. We included score reduction, setup, any
transfer and the final calculation. We excluded compilation
and computing the reference probabilities.

We took each method's median time in each case. We chose the
fraction and the count with the lowest geometric mean of those
times across the training cases. Each case had equal weight.
We saved the choices separately for each machine and layout
before timing the validation cases.

For validation we treated 24 of 80, 48 of 96 and 70 of 112 people.
We used the same four positions in each rank distribution.
We also changed the blocks to 1 of 2, 1 of 4, 3 of 4 and 2 of 7,
again with two copies. We used a step of 400 for widely spaced
scores instead of 1,000 and added one to the lowest score in
each block. The 18 cases represent four designs.

## Did the fraction predict which method would be faster?

We treated crossing the chosen threshold as a prediction that
starting with arrays would beat keeping the map. In the first
comparison we allowed 16 MiB for two arrays. Every array fit.
These are the choices we saved and the number of correct predictions
in 18 validation cases. We compare median times within each layout.

| Computer | Array | Fraction | Count | Fraction correct | Count correct | Always predict array |
|---|---|---:|---:|---:|---:|---:|
| Laptop | Full | 0.05% | 16 | 16 | 14 | 13 |
| Koelsch | Full | 0.25% | 256 | 15 | 15 | 9 |
| Laptop | Smaller | 0.25% | 16 | 16 | 11 | 16 |
| Koelsch | Smaller | 0.25% | 16 | 15 | 12 | 15 |

With the smaller arrays the fraction rule gave the same answer
every time. With the full arrays the rule missed some chances to
save time. For example, on Koelsch we treated 70 of 112 people.
At 128 rank points below the maximum we had at most 744 entries.
At 0.25% of 380,276 cells we needed at least 951 to switch.
We stayed with the map and took 9.01 ms. We took 6.41 ms switching
at 256 entries and 4.75 ms starting with arrays.

## Did switching save time?

We divided each validation time under the fraction rule by the
time under each alternative. We report the geometric mean of the
18 ratios. A ratio above one means the fraction rule took longer.

| Array budget | Computer | Array | Fraction / count | Fraction / map | Fraction / immediate arrays |
|---|---|---|---:|---:|---:|
| 16 MiB | Laptop | Full | 1.034 | 0.544 | 1.071 |
| 16 MiB | Koelsch | Full | 1.014 | 0.734 | 0.793 |
| 16 MiB | Laptop | Smaller | 0.998 | 0.494 | 1.107 |
| 16 MiB | Koelsch | Smaller | 0.992 | 0.636 | 1.106 |
| 2 MiB | Laptop | Full | 0.997 | 0.823 | 0.993 |
| 2 MiB | Koelsch | Full | 1.000 | 0.902 | 0.913 |
| 2 MiB | Laptop | Smaller | 0.989 | 0.493 | 1.094 |
| 2 MiB | Koelsch | Smaller | 0.987 | 0.680 | 1.074 |

In the second comparison we kept the same thresholds and repeated
the validation cases at fastRI's 2 MiB limit. We ran eight rounds
with four methods. We alternated layout order and gave each method
each position twice. When the arrays did not fit, all four methods
used the map. We included those times in the table. We excluded
those cases from the [second prediction comparison](budget-summary.csv).
Eight full arrays exceeded 2 MiB on each machine. One smaller array
exceeded 2 MiB on Koelsch. All smaller arrays fit on the laptop.

We spent time building the map even when we correctly predicted
that arrays would be faster. At 16 MiB on Koelsch the smaller arrays
were faster than the map in 15 cases. After starting with the
map and switching, we beat the map alone in 11 cases.

We timed full arrays before smaller arrays in the first comparison.
We would use these data to compare rules within each layout.
Other jobs were running on Koelsch. We would not rely on a
difference of a few percent to change the package default.

## Reproduction

These commands use the original full arrays. We can
[prepare a temporary copy](../array-layout/REPRODUCE.md#preparing-the-original-full-arrays)
before running them with the current checkout.

We used fastRI 0.0.0.9007, R 4.6.2, testthat, Python 3 and
C++17 or later. On Koelsch we used mambaR461 and set
PKG_CXXFLAGS=-O2. We ran these commands from the repository root
with fastRI installed. On the second computer we set host to
koelsch. We used a fresh directory on each machine.

```sh
set -eo pipefail
host=laptop
root="$PWD"
work=$(mktemp -d)
cp dev/exact-spacing/spacing.{cpp,R} dev/exact-switch/{prepare.py,narrow.h} "$work/"
cp dev/occupancy/*.{R,py,h} "$work/"
cd "$work"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TESTTHAT_EDITION=3
python3 generate.py "$root"
R CMD SHLIB spacing.cpp
R CMD SHLIB trial.cpp
Rscript --vanilla test-occupancy.R
Rscript --vanilla test-study.R
Rscript --vanilla test-report.R
Rscript --vanilla time.R "$host"
Rscript --vanilla test-budget.R "$host"
Rscript --vanilla budget.R "$host"
Rscript --vanilla test-budget.R "$host"
```

We saved each computer's three CSV files in this directory.
With those six files present, `Rscript --vanilla report.R`
recreates the summaries and the individual validation comparisons.
Times in the CSV files are in seconds per call. In the trial files
`ppm500` means 500 parts per million or 0.05% of one array.
`entries` gives the number of entries transferred. We used
`peak`, the largest number retained at any step, only to check
the completed run. We never used it to decide whether to switch.

For each rank case we checked the inclusive probability against
`pwilcox()`. For each blocked case we enumerated all assignments
with their multiplicities. We checked both tails separately in
the transfer tests. The largest relative error in the first
timing comparison was below 2e-14. The numbers of cells, peak
entries and decisions at a given threshold agreed across machines
whenever both arrays fit.
