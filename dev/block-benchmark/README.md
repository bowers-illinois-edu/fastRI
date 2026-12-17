# Generating assignments within blocks

We timed four assignment generators, including the internal fastperm
function in `R/blocked-randomization.R`. The measurements exclude
scoring and inference. The earlier three-package run is preserved in
`block-results.csv` and `summary.csv`. The new comparison uses
`four-results.csv` and `four-summary.csv` for all four packages.

We used 10,000 units in equal-sized blocks. Each draw treated one
unit per pair, five per block of ten or 25 per block of 50. We timed
setup and two batches of 100 draws each. We kept both matrices so
we could verify the treated counts for every block and draw after
timing. The four implementations need not generate identical draws
with a given seed. We checked how changing the batch size affected
each one separately on a small design with a pair and a triple. For fastperm we also compared
the two batches with one batch of 200 for every timed design and seed.
We checked both the ordered assignments and the final random-number
state after recording time and peak memory.

The scripts source these files from sibling repositories by default.

| Repository | Revision | File |
| --- | --- | --- |
| CMRSS_jake | 5a42ef2 | R/CMRSS_SRE.R |
| riposte | 4d5f8c2 | R/rerandomize.R |
| RItools | a27b6fe | R/sigma_x_test.R |

We used CMRSS's internal batch function with a cache shared across
both batches. We used riposte's internal generator to exclude the
observed assignment. RItools normally scores a draw as soon as it
generates it. We collected its draws into matrices for this comparison.
CMRSS returned integers and the other three returned doubles. These
memory measurements do not describe full analyses in those packages.

From the fastperm root on Linux with GNU utilities, the commands are

```sh
bash dev/block-benchmark/run.sh
Rscript --vanilla dev/block-benchmark/summarize.R
```

The run script creates a directory named blocks. To inspect the saved
results alone, the commands from the fastperm root are

```sh
cd dev/block-benchmark
Rscript --vanilla summarize.R
```

On Koelsch we used R 4.6.2 and one OpenBLAS thread per process. For each
block size and seed we ran four R processes concurrently, one per
generator. Peak resident memory includes R startup and is measured
in MiB (1,048,576 bytes) before checking the draws. The summary gives
median elapsed seconds, their range and median and maximum peak memory
across seeds 801, 802 and 803.

## Why compare the two inner loops separately?

The four-package benchmark includes startup of the generator in a fresh
R process. For a second comparison we ran one method at a time after
a small example had exercised each function. We used 200 blocks of 50
units, with 25 treated in each, and kept the two batches of 100 draws.
For each of seven seeds we changed the order of the methods at random.
The two benchmarks differ in how we scheduled the runs, so compare
times within each benchmark.

From the fastperm root the command is

```sh
Rscript --vanilla dev/block-benchmark/compare-storage.R
```

The script writes storage.csv. To summarize the saved runs from the
fastperm root, use

```r
x <- read.csv("dev/block-benchmark/storage.csv")
aggregate(elapsed ~ method, x, median)
```

The matrix and vector variants in storage.R use the same calls to
`sample.int()`. The vector variants finish a column before copying
it into the matrix. The matrix variants fill one block at a time in
the output matrix. The named variants keep the names on the vectors
of block sizes and treated counts. The plain variants remove them.
The length variant obtains the size of a block from its row indices,
as RItools does. We compare checksums of both matrices and the final
random-number state across methods for every seed.

## Comparing fastperm before and after removing names

We ran both versions on Koelsch with R 4.6.2 and one OpenBLAS thread.
For each seed and design we ran each version first once and second once.
The script checks both matrices and the final random-number state
before writing names.csv. The saved times are in seconds.

From the fastperm root, these commands reconstruct the earlier function
in a temporary directory and run the comparison there.

```sh
work=$(mktemp -d)
patch -o "$work/before.R" R/blocked-randomization.R < dev/block-benchmark/restore-names.patch
ln -s "$PWD/R" "$work/R"
script="$PWD/dev/block-benchmark/compare-names.R"
(cd "$work" && OPENBLAS_NUM_THREADS=1 Rscript --vanilla "$script")
```

## Updated fastperm and RItools for 25 treated per block of 50

On both machines we used R 4.6.2 and the adapters in generators.R.
We timed setup and collection into matrices, then checked every
assignment and the final random-number state. We retained both sets
of draws for comparison. This uses more memory than scoring and
discarding each batch. We ran each seed in both orders.

From the fastperm root, the first command fixes total output at two
million entries. The second generates 200 assignments for 100,000
units. Each batch contains one million entries.

```sh
OPENBLAS_NUM_THREADS=1 Rscript --vanilla dev/block-benchmark/compare-ritools.R
OPENBLAS_NUM_THREADS=1 Rscript --vanilla dev/block-benchmark/compare-ritools.R --fixed
```

The scripts write ritools.csv and fixed.csv in the working directory.
In this directory those filenames hold the Koelsch runs. The laptop
files have the suffix -laptop.csv. The first run collected two batches
with two explicit calls. We generalized that step to lapply for the
second run, which collects 20 batches. Times are in seconds.

## Timing 1,000 and 10,000 draws without keeping every assignment

From the fastperm root, with the same sibling repositories as above,
we can repeat both study sizes with

```sh
OPENBLAS_NUM_THREADS=1 Rscript --vanilla dev/block-benchmark/stream-ritools.R 10000
OPENBLAS_NUM_THREADS=1 Rscript --vanilla dev/block-benchmark/stream-ritools.R 100000
```

We used R 4.6.2 and seeds 901 and 902. We ran the laptop jobs in
sequence. On Koelsch we ran a separate R process for each study size
and seed concurrently. The files stream-10000.csv and stream-100000.csv
hold the Koelsch results. The filenames for the laptop end in
-laptop.csv. Each row reports cumulative seconds through that draw
count. The first 1,000 draws are part of the 10,000.

We timed setup and each call for a batch. Both generators returned
one million entries per batch. We alternated which generator ran
first and restored its random-number state before each timed call.
Outside the timed calls we compared the returned matrices and the
random-number states. We retained only the most recent batch for
each generator. Garbage collection during a call counts toward that
generator's time. Both ran in the same R process, so either could
trigger collection of memory used by the other.

## Complete RItools permutation tests

We used RItools a27b6fe and R 4.6.2. From the fastperm root, with
RItools checked out next to fastperm, the commands for one machine are

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
work=$(mktemp -d)
for n in 10000 100000; do
  for seed in 901 902; do
    Rscript --vanilla dev/block-benchmark/run-full.R "$n" "$seed" || exit 1
    mv full-"$n"-"$seed"-*.csv "$work/"
  done
done
Rscript --vanilla dev/block-benchmark/summarize-full.R "$work" "$work/results.csv"
```

We ran these four jobs sequentially on the laptop and concurrently on
Koelsch. Each job ran the correctness tests before timing. Seed 901
ran RItools first and seed 902 ran fastperm first. Each draw count
started a fresh test with its own setup and the same seed, so the first
1,000 assignments also occur in the longer run.

The columns RItools and fastperm in full-laptop.csv and full-koelsch.csv
give elapsed seconds for sigma_x_test with the original simulation code
and with the replacement in full.R. We kept the default covariance,
observed statistic, eigenvalue calculation and p-value code in RItools.
We excluded construction of the synthetic input matrices, loading
source files, correctness checks and formula parsing. We retained the
simulated statistics and used the default fastperm batch size of
one million entries divided by the number of units.

The hits column counts simulated statistics at least as large as the
observed statistic. The p column equals (hits + 1) / (draws + 1).
The max_diff column gives the largest absolute difference between
corresponding simulated statistics. The script checks each score
within tolerance and requires exact agreement on every tail decision,
the observed statistic, the p-value and the final random-number state.

## Compiled sampler in development

The package is now fastRI. Earlier result files retain the fastperm
label. Rcpp and a C++ compiler are needed only for this experiment.
The package build excludes dev/. From the repository root with
RItools a27b6fe in ../RItools, we ran

```sh
Rscript --vanilla dev/block-benchmark/test-compiled.R
work=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla dev/block-benchmark/run-compiled.R "$work/times.csv"
```

The script compiles subsets.cpp before timing. With seed 901 we
ran RItools, the prototype and coin, in that order. We reversed the
order for seed 902. The prototype replaces only assignment generation
in the batched test. It still returns a matrix for each batch.
We used R 4.6.2 with Rcpp 1.1.2 and coin 1.4-6 on the laptop.

RItools, compiled and coin give elapsed seconds. We check that RItools
and the prototype return the same p-value (p) and agree on each
draw's tail membership. max_diff is the largest absolute difference
in their simulated statistics. For coin we include formula processing
and record its own Monte Carlo p-value (coin_p). Its draws differ.
See diagnostics/README.md for the comparison of observed statistics.

The sampler targets the direct subset loop for blocks of 50.
When the pure R generator samples from a table of small subsets,
we do not generally expect the same assignments for the same seed.
We skip blocks with fixed treatment, as in fastRI.
