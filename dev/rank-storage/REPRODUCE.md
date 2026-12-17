# Reproducing the comparison

We used R 4.6.2, fastRI 0.0.0.9007, testthat, gmp, Python 3 and
C++20. The laptop used Apple clang 21.0.0. On Koelsch we used
GCC 15.3.0 in mambaR461 with PKG_CXXFLAGS=-O2. We installed
fastRI in a private library on each computer.

We used sibling checkouts of riposte (c6199d6), CMRSS_jake
(0c1c35a) and RIQITE (9fb3074). We read their R functions in
separate environments in [scores.R](scores.R). We drew the
teacher data from CMRSS_jake/data/electric_teachers.rda.
The case with 60 people comes from RIQITE's
tests/testthat/test-whole-number-switching-and-supplied.R.
We checked it against pval_quantile() with switch = FALSE.
We adapted the [earlier benchmark](../gaps/README.md) for the
[two storage methods](../exact-switch/README.md).

These commands use the original full arrays. We can
[prepare a temporary copy](../array-layout/REPRODUCE.md#preparing-the-original-full-arrays)
before running them with the current checkout.

For score generation set repos to the original directory containing
the three sibling repositories.

From the fastRI directory, with this checkout installed in an
R library on the search path, we used the following commands.
On Koelsch we set host=koelsch. We generated scores.csv once
on the laptop and copied it to the working directory on Koelsch.
We did not copy the teacher data. The SHA256 of scores.csv was
5b89c62a1727330f994f1e97e33c011269c6b273842c6b58e103d3778ed43447
on both machines.

```bash
set -eo pipefail
host=laptop
repos=${repos:-$(dirname "$PWD")}
work=$(mktemp -d)
mkdir "$work/src"
cp src/{exact_table.h,exact_linear_tail.cpp} "$work/src/"
cp dev/exact-spacing/spacing.{R,cpp} dev/exact-switch/{prepare.py,narrow.h} "$work/"
cp dev/gaps/{generate.py,predict.h,predict.R} dev/rank-storage/{*.R,run.sh} "$work/"
cd "$work"
export TESTTHAT_EDITION=3 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "$host" = laptop ]; then
  Rscript --vanilla export.R "$repos"
  Rscript --vanilla test-scores.R "$repos"
else
  export PKG_CXXFLAGS=-O2
  cp "$repos/fastRI/dev/rank-storage/scores.csv" .
fi
bash run.sh "$host"
mkdir repeat
cp spacing.so trial.so scores.csv predict.R spacing.R study.R time.R test-results.R repeat/
cd repeat
Rscript --vanilla time.R "$host"
Rscript --vanilla test-results.R "$host"
```

With both computers' CSV files in the same directory and their
second runs in repeat/, Rscript --vanilla report.R produces
[medians.csv](medians.csv). We give times in seconds per call.
For each case we divided the median time with the map by the
median with arrays. We left the ratio blank (NA) when only the
map fit. The small column gives the required array bytes. The
peak column gives the largest number of distinct combinations of
treated count and partial sum retained after processing a score.

We timed the direct choices with the 16 MiB ceiling. We verified
separately which method fastRI's experimental code used under
both ceilings. Changing the ceiling leaves the array dimensions
unchanged when both ceilings permit the allocation. We allowed
100,000 retained combinations per table. We checked both
probabilities against an [independent calculation](reference.R).
For one or two sites we enumerated assignments within each site.
For seven sites we computed each site's complete distribution
of rank sums and combined all seven distributions in R.
