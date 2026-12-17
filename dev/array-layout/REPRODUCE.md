# Comparing two array layouts

We reused the [55 score vectors and reference probabilities](../rank-storage/README.md).
The [score preparation instructions](../rank-storage/REPRODUCE.md)
identify the package checkouts and data.

We used the installed private function fastRI:::.exact_linear_tail()
for the full arrays. For the smaller arrays we copied its R wrapper
and changed the C++ function it calls in a private environment.
We adapted the [earlier code for smaller arrays](../exact-switch/README.md)
in [build.py](build.py). Both versions use the same algorithm
to count assignments. Both use the map if the two arrays exceed
the budget. The space figures exclude the map and other memory
R uses.

We compared both layouts with the original integer scores. We
also compared them after [removing common spacing](../../docs/exact-spacing.md).
We included that step in each timed calculation for the reduced
scores. In both comparisons, we included the R checks, allocation,
calculation of one inclusive upper tail and return of the p-value
and storage information. We excluded construction of the scores.

We ran two R sessions per computer. In each we ran a warmup
and eight timed rounds per case at each of two memory limits.
Each of the four choices occupied each position twice. We alternated
which limit we used first. For each round we divided elapsed time
by the number of calls. We made one call for the seven-site study,
five for two sites and 24 for the other cases.

We used fastRI 0.0.0.9007 installed in a private library on each
host with R 4.6.2 and testthat. We compiled both C++ versions
with C++20 and -O2 on each computer. We used Apple clang 21 on
the laptop and GCC 15.3 in mambaR461 on Koelsch. The code needs
Python 3 to prepare the experimental C++ source.

## Preparing the original full arrays

For the historical timings we used the full arrays in fastRI
0.0.0.9007. Since then we have changed both C++ files that the
benchmark scripts read. The copies at git commit ca7752a are
identical to the originals we timed. To reproduce those runs
from the current fastRI directory we can restore just these files
and install the resulting package in a temporary directory.
This leaves the working tree alone.

```bash
set -eo pipefail
repos=$(dirname "$PWD")
base=$(mktemp -d)
mkdir "$base/fastRI" "$base/lib"
cp -R DESCRIPTION NAMESPACE LICENSE R man dev "$base/fastRI/"
mkdir "$base/fastRI/src"
cp src/*.{cpp,h} "$base/fastRI/src/"
git archive ca7752a src/exact_linear_tail.cpp src/exact_table.h |
  tar -xf - -C "$base/fastRI"
export R_LIBS="$base/lib${R_LIBS:+:$R_LIBS}"
R CMD INSTALL -l "$base/lib" "$base/fastRI"
cd "$base/fastRI"
```

For the rank score inputs we reused the saved scores.csv. When
regenerating those inputs from sibling checkouts we set repos
to the original parent directory of the fastRI repository.

## Commands

We started in the fastRI directory with the package on the R
library path. We set host=koelsch on the second computer.

```bash
set -eo pipefail
host=laptop
work=$(mktemp -d)
mkdir "$work/src"
cp src/{exact_table.h,exact_linear_tail.cpp} "$work/src/"
cp dev/exact-spacing/spacing.{R,cpp} dev/exact-switch/narrow.h "$work/"
cp dev/rank-storage/{scores.csv,study.R} "$work/"
cp dev/array-layout/{*.R,build.py,run.sh} "$work/"
cd "$work"
if [ "$host" = koelsch ]; then
  export PKG_CXXFLAGS=-O2
fi
bash run.sh "$host"
```

We collected laptop-1.csv, laptop-2.csv, koelsch-1.csv and
koelsch-2.csv in the same working directory. With these four
files we ran the following commands.

```bash
TESTTHAT_EDITION=3 Rscript --vanilla test-combined.R
Rscript --vanilla report.R
```

In [medians.csv](medians.csv) full and small give median seconds
per call. We divided full by small for the ratio. Above one
means we took less time with the smaller layout. In the direct
column we give the ratio only when both arrays fit. A zero in
either byte column means we used the map for that layout.

In [decisions.csv](decisions.csv) winner summarizes direct comparisons
across the four sessions. We use fallback when any session required
a map. The policy column includes all timings, even those with
a map. We report small or full only if the other method took at
least 1.10 times as long in all four sessions. We report mixed
otherwise.
