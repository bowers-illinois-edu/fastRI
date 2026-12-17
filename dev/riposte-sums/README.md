# Direct sums of riposte's six default scores

I used R 4.6.2 and an optimized temporary installation of fastRI
0.0.0.9004 containing the internal `sample_rank_sums()`. The older
riposte calculation used 0.0.0.9017 at commit
`4d5f8c262889d85c19a419b30803a2f3f3ce8b8e`. The draft exact
functions came from a separate snapshot of riposte on December 14.
Neither installed package needs a change. The scripts require
`gmp` and `testthat` in the development environment.

## Reproduction

Run from fastRI's root with the older riposte installation on the
R library path. The commands copy the reference files from the
sibling riposte checkout without loading or modifying that checkout.
The checksums identify the copies I used. If the files have changed,
results with a later draft may differ.

```sh
work=$(mktemp -d)
mkdir "$work/lib"
export R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}"
export RIPOSTE_EXACT_HELPER="$work/reference.R"
export RIPOSTE_EXACT_SOURCE="$work"
cp ../riposte/tests/testthat/helper-exact.R "$work/reference.R"
cp ../riposte/R/exact-{outcomes,scores,sums}.R "$work/"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R CMD INSTALL --preclean --library="$work/lib" .
Rscript --vanilla dev/riposte-sums/test-direct.R
Rscript --vanilla dev/riposte-sums/check-riposte.R > "$work/enumeration.csv"
Rscript --vanilla dev/riposte-sums/compare.R
Rscript --vanilla dev/riposte-sums/timing.R > "$work/timing.csv"
Rscript --vanilla dev/riposte-sums/widths.R > "$work/widths.csv"
Rscript --vanilla dev/riposte-sums/summarize.R
```

The SHA-256 checksums of the four test inputs were

```
08c74c5123a8e547a2eb73ed8bb93347944264d828dac6605b2a1b3b6a5d40e4  reference.R
a560a8fe199ffd1c943a55f99aa8838a49808f2d132b37fa5f8e9182b399f82d  exact-outcomes.R
1a73048a8af0f8cfbe5d2979c22e3418c7767d5656cb541303337ef403b4547a  exact-scores.R
0635fc9c06fb47e7cb974de0e2fcb3a38d53d8d1f3d18a31346b529695768b5d  exact-sums.R
```

## What each calculation checks

- In `test-direct.R` I supplied the exact scores from riposte's test
  helper and compared fastRI's sums with independent products of the
  assignment matrix and those fractions. The large test uses counts
  for each of four outcome values to avoid a matrix of pairwise distances.
- In `check-riposte.R` I used riposte's draft calculation on the
  laptop to compare the six signed sums and every component p-value.
  I used all three alternatives with mid-p and ordinary randomization
  p-values. The observed row comes first. I kept every random recurrence.
  In a separate comparison I kept each of the 60 possible assignments
  once. In [enumeration.csv](enumeration.csv) each row gives the treated
  unit numbers and the combined p-values when we observe that assignment.
  I divided outcomes by $2^{30}$ exactly for `exact`. For `digits15`
  I then read the rescaled outcomes at 15 significant digits.
- In `compare.R` I compared these rules with riposte 0.0.0.9017's tolerance.
  The gift example uses all six assignments. The comparison of units
  uses the observed assignment and 1,000 draws with seed 51.
  See [comparison.txt](comparison.txt).

## Timing and memory

In `timing.R` I treated the first 25 of each block of 50 in ten blocks.
I generated 500 standard normal outcomes with seed 63. I used two
data sets, one recorded to two decimal places and one at 15 significant
digits. The time starts with the six exact score vectors, after
riposte's test helper constructs them. Both methods split the scores
into signed whole-number parts. Both use fastRI's C++ sampler.
The matrix method computes all sums by `crossprod()` in batches of
up to 2,000 draws. The direct method sums the parts in C++.

The `encode` column includes forming the parts and the observed row.
The `draw_sum` column covers random draws and summing. The `finish`
column includes reconstructing signed integer totals, ordering each
column and computing the six-component minimum-p result. Within each
component, all totals have the same positive denominator. We can rank
their numerators directly. The reported `total` excludes the checks
against exact fractions and the check of the final random number state.
I ran three seeds in one process on each machine after a warmup.
[The summary script](summarize.R) reads [laptop.csv](laptop.csv) and
[koelsch.csv](koelsch.csv) and checks the reported p-values across runs.

In `widths.R` I calculated how many columns the largest scaled Huber
numerator requires, using the first 50 through 100,000 outcomes of a
separate draw with seed 63. I checked the predicted widths against
actual matrices at 50 and 500 units. The [space estimates](widths.csv)
give bytes for the Huber score matrix alone divided by 1,048,576.
They exclude copies, other scores, temporary storage and output.

## Huber sums within blocks

I used the frozen test helper above and the same fastRI installation.
The isolated DLL uses fastRI's sampler and the system GMP C++ headers
and libraries. It adds no package dependency. I used Homebrew GMP on
the laptop and the GMP in the R environment on Koelsch. The following
commands continue in the shell from the reproduction section.

```sh
export HUBER_WORK="$work/huber"
mkdir -p "$HUBER_WORK"
export GMP_PREFIX=/opt/homebrew/opt/gmp
# In the Koelsch conda environment use GMP_PREFIX="$CONDA_PREFIX".
sh dev/riposte-sums/build-huber.sh
Rscript --vanilla dev/riposte-sums/test-huber-blocks.R
python3 dev/riposte-sums/run-huber.py > "$work/paired.csv"
python3 dev/riposte-sums/run-huber.py --large > "$work/large.csv"
Rscript --vanilla dev/riposte-sums/summarize-huber.R
```

To repeat the measurements on another machine with identical scores,
copy the five generated `h-*.rds` files to its `HUBER_WORK`. Add
`--prepared` to both Python commands there. With seed 63 the third
outcome printed at 15 significant digits was 0.492405857434847 on
the laptop and 0.492405857434846 on Koelsch. I used the laptop's
files on both machines for the reported comparisons.

In [huber-timing.R](huber-timing.R) I use 25 treated units in each
block of 50. Both methods use the same C++ code, batches of 128
draws and a separate first row for the observed assignment. With
one denominator for the study, I sum across blocks directly. With
one per block, I first sum within blocks. I then combine pairs of
totals using their least common denominator until I have one total.
I use integer numerators to compute every two-sided Huber mid-p.

Each R process warms up on two blocks. I time preparation of the
supplied scores, sampling and summing, then ordering and computing
p-values. The input file and warmup precede the timer. The peak
resident memory from `wait4` covers the whole process, including
startup and saving the results. The score columns alone need eight
bytes per entry. Neither measurement includes creating the inputs.

The Python script checks the SHA-256 digest of the saved denominator,
all signed numerators, all p-values and the final random number state
for each pair. I used three seeds for 500 and 5,000 units. For
100,000 units I used seed 901 and only the block method. I appended
the two large runs without the header to each machine's paired CSV.
The summary script reads [huber-laptop.csv](huber-laptop.csv) and
[huber-koelsch.csv](huber-koelsch.csv), checks the digests across
machines and prints medians. The large runs have one observation
per machine and draw count.

## Six sums in one pass and the two-sided minimum-p test

I used the same frozen inputs as above plus the December 14 draft
of `exact-quadratic.R` (SHA-256
`6b716007b1088b4d961903523259166c8e28d24410f6c0d4b14e2ed522dbadf4`).
I kept the draft in a private R environment with the old installed
riposte namespace as its parent. The experiment does not change
the installed packages.

Starting with the environment in the Huber section, these commands
compile the current adapter, run the tests and benchmark both methods.
Use a fresh work directory with the four frozen files when replicating.

```sh
cp ../riposte/R/exact-quadratic.R "$RIPOSTE_EXACT_SOURCE/"
sh dev/riposte-sums/build-huber.sh
Rscript --vanilla dev/riposte-sums/test-huber-blocks.R
Rscript --vanilla dev/riposte-sums/test-joint.R
Rscript --vanilla dev/riposte-sums/joint-timing.R inputs
Rscript --vanilla dev/riposte-sums/check-joint-order.R
python3 dev/riposte-sums/run-huber.py --joint --prepared > "$work/joint.csv"
Rscript --vanilla dev/riposte-sums/summarize-joint.R
```

To run on two machines, copy `$HUBER_WORK/outcomes.rds` from the first
to the second instead of running the inputs command again. I generated
the file on the laptop from 5,000 standard normal draws with seed 63.
Its SHA-256 was
`d4e601c1759ab06e9aa852b6c4038eee2bb740654faaa6bf3397d683e65776d8`.
I used the first 500 or all 5,000 outcomes. For `places2` I recorded
outcomes to two decimal places. For `digits15` I used the draft's
default reading of the supplied numbers. I treated the first 25 of
each block of 50.

In [joint.R](joint.R) I call the draft's scoring and covariance
functions separately for each block. Both methods use batches of
128 draws. For `replay` I generate the first five sums with fastRI's
existing compiled routine. I restore the starting random state
before drawing again for Huber. For `joint` I call C++ once per
batch for all six. The C++ code returns the number of draws actually
completed. Both methods prepend the observed assignment once.
I compute the quadratic using the draft's rule for retaining sums.
I double each off-diagonal term to use the symmetry of the inverse.
I compute mid-p values for each of the six sums and the quadratic.
I give ties full weight in the comparison of the minima.

For each run I started a new R process and warmed up with eight
draws on the first two blocks. The timer includes reading the
recorded numbers as fractions, scoring, preparation, drawing and
summing, the exact quadratic and the p-values. It excludes loading
the file, warmup and saving the results. The peak memory measurement
includes those steps. In the replay code the sampler also checks the
row indices in each batch. The timings compare the two implementations.

The Python script checks all signed sums and the quadratic as exact
numerators and denominators, the retained scores, all component and
combined p-values and the final random state. The summary script
checks the saved binary result hashes across [the laptop](joint-laptop.csv)
and [Koelsch](joint-koelsch.csv). It prints separate medians and paired
time differences. The three seeds are 901, 902 and 903.

[check-joint-order.R](check-joint-order.R) reproduces the change in
the draft's Huber scores when two rows change places. It also checks
for distinct absolute deviations that round together in the benchmark
inputs. The final comparison uses the draft's matrix calculations for
all seven p-values at 500 units and 1,000 draws on the laptop.

I repeated the one-pass measurements with separate timers for the
covariance, selection, inversion, weights and quadratic evaluation.
See [profiling commands](profile-quadratic.md) and
[results](../../docs/quadratic-timing.md).

## Four ways to compute the quadratic statistic

I used the same installation, four draft files and test helper as
in the one-pass experiment. The [saved synthetic outcomes](outcomes-63.txt)
preserve each number from the laptop in hexadecimal. I used
`sprintf("%a", x)` on the outcomes from seed 63. Regenerating the normal
draws on Linux had changed some last digits. I copied the original
RDS file to Koelsch. With R 4.6.2 the commands below reconstruct
that file from the text. The driver checks its SHA-256 before timing.

From the same shell environment as above, use a fresh working
directory on each host.

```sh
export HUBER_WORK=$(mktemp -d)
sh dev/riposte-sums/build-huber.sh
Rscript --vanilla dev/riposte-sums/test-huber-blocks.R
Rscript --vanilla dev/riposte-sums/test-joint.R
Rscript --vanilla dev/riposte-sums/test-quadratic-cpp.R
Rscript --vanilla -e '
  x <- as.numeric(readLines("dev/riposte-sums/outcomes-63.txt"))
  saveRDS(x, file.path(Sys.getenv("HUBER_WORK"), "outcomes.rds"), compress = FALSE)
'
python3 dev/riposte-sums/run-huber.py --quadratic --prepared > "$HUBER_WORK/times.csv"
```

Each version draws all six sums together with the same C++ sampler.
The names in the CSV files indicate which additional calculations I
moved to [C++](quadratic.cpp).

| Version | Null covariance | Evaluation for each assignment |
|---|---|---|
| joint | R | R |
| cov | C++ | R |
| eval | R | C++ |
| both | C++ | C++ |

In both languages I used GMP for exact arithmetic. I kept the
selection of sums, inversion, weights and p-values in R. The
`quadratic` time includes covariance, selection, inversion, weights,
evaluation and conversion between R and C++. The `total` time also
includes computing scores, preparing the sampler, drawing treatment,
summing scores and computing p-values. Each run used a separate
process with the same warmup as the one-pass experiment. I measured
peak resident memory for the whole process.

I rotated the order of the four versions across 24 sets of runs on
each machine. Each version ran first six times overall. With three
seeds I could not balance order within a single setting. The seeds
change assignments only. The smaller study uses the first 500 of
the same 5,000 outcomes.

I saved the output from each machine in [quadratic-cpp-laptop.csv](quadratic-cpp-laptop.csv)
and [quadratic-cpp-koelsch.csv](quadratic-cpp-koelsch.csv).
`Rscript --vanilla dev/riposte-sums/summarize-quadratic.R` checks
all 192 results against the original one-pass runs and compares
the four versions within each seed. It reports median times and
the median of the three ratios of R time to time with both changes.
The latter can differ from the ratio of median times.

## Batch sizes for the quadratic on Koelsch

I reused the environment, compiled code and outcomes above. Once
`outcomes.rds` is in `HUBER_WORK`, the following commands reproduce
the comparison without repeating the four-version experiment.

```sh
Rscript --vanilla dev/riposte-sums/test-quadratic-batches.R
python3 dev/riposte-sums/run-huber.py --batches --prepared > "$HUBER_WORK/batches.csv"
Rscript --vanilla dev/riposte-sums/summarize-batches.R "$HUBER_WORK/batches.csv"
```

With no file argument the summary reads [the saved results](batches-koelsch.csv).
The [report](../../docs/quadratic-batches.md) compares the full test
and peak memory. I kept 128 draws per sampler call. The `eval_batch`
column gives the number of rows of exact sums per call to the quadratic
calculation. The observed row comes first. For 10,000 draws the last
batch can contain fewer rows than requested.
