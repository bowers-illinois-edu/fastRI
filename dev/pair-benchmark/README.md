# Reproducing the matched pair comparison

I used fastRI 0.0.0.9005 at commit 9449308, R 4.6.2 and libcoin 1.0-13.
I used Apple clang 21 on the laptop and GCC 15.3 on Koelsch.
I verified the same compiler flags including `-O2` for both fastRI builds
on each machine. I verified identical C++ sources across machines.
The scripts require a Unix shell, patch,
Python 3, the R build tools, testthat and libcoin.

From the fastRI root at that commit, with this dev directory present,
I ran the following on each machine. The temporary directory holds
a separate installation of the original package and the experimental
shared library. The commands leave the package source unchanged.

```sh
set -eu
machine=laptop  # On Koelsch I used machine=koelsch.
work=$(mktemp -d)
mkdir "$work/lib" "$work/repo"
git archive 9449308 | tar -xf - -C "$work/repo"
export PKG_CXXFLAGS=-O2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}" PAIR_LIB="$work/pairs.so"
R CMD INSTALL --library="$work/lib" "$work/repo"
sh dev/pair-benchmark/build.sh "$work"
Rscript --vanilla dev/pair-benchmark/test-mixed-strata.R
python3 dev/pair-benchmark/run.py "$work/$machine-10000.csv" 10000
python3 dev/pair-benchmark/run.py "$work/$machine-100000.csv" 100000 901
echo "$work"
```

Each R process timed one upper-tail test of the treated sum of scores
from -2 through 2. I used seed 63 for the scores. I timed setup, the
observed statistic, sampling, the sampled sums and the p-value. I excluded
library loading, input generation and verification. The libcoin time
includes its calculations of expectation and covariance. These times
compare complete tests. They do not isolate sampling time. Peak memory includes
the entire R process, including startup and verification. Each process
loaded both packages and the prototype. The methods ran one at a time.

In the paired study I treated the first unit of each pair. In the other
strata I treated the first 1 of 3, 2 of 3, 12 of 56, 19 of 57, 29 of 58,
10 of 100, 90 of 100 and 87 of 123 units. I repeated this pattern of
500 units as needed. In the mixed study I put half the units in pairs.
In all three studies half the units received treatment.

For 10,000 units I rotated the order of methods across seeds 901 to 903.
For 100,000 units I ran one comparison at seed 901. Within a method and
design the first 1,000 draws recur in the run with 10,000 draws at the
same seed. I use the two runs to compare cost at different draw counts. In the CSV files
`B` is the number of sampled assignments. The `hits` column includes
`ties`. The `p` column includes the observed assignment once more.
For libcoin I recorded the scalar upper-tail result from `doTest()`
in `native`. I checked it against `hits / B` and reported the common
p-value. For fastRI I calculated the p-value in R from the sampled sums.

I copied the four CSV files here. From the package root,
`Rscript --vanilla dev/pair-benchmark/summarize.R` checks agreement
between machines and prints median seconds and peak memory in MiB.
The `sha256` column covers the ordered sums and the final state of R's
random number generator. Without pairs I also compared the serialized
R objects byte for byte between current fastRI and the prototype.
