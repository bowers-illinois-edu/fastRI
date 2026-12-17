# Several rank sums per assignment

Both methods use fastRI's C++ sampler. See
[the combined tests](../../docs/combined-sums.md) for results. I used
R 4.6.2 and fastRI 0.0.0.9004 with the internal `sample_rank_sums()`
prototype. I used these versions of the downstream R code.

| Package | Version | Commit |
| --- | --- | --- |
| RIQITE | 1.0.2 | `9fb3074c022c9937b2207caf4ced769e716065ee` |
| CMRSS | 0.2.25 | `575f9db68199707a8edb76dde103cbaa429f88dc` |
| riposte | 0.0.0.9017 | `4d5f8c262889d85c19a419b30803a2f3f3ce8b8e` |

I used temporary libraries with Apple clang 21 on the laptop and
GCC 15.3 on Koelsch, both at `-O2`. Reproduction needs Python 3 on
macOS or Linux and the R dependencies of these packages including
`gmp`. I used the sibling directories below. The tests use CMRSS's
independent reference for arbitrarily large integers.

```sh
work=$(mktemp -d)
mkdir "$work/lib"
export R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}"
for package in ../RIQITE ../CMRSS_jake ../riposte .; do
  R CMD INSTALL --library="$work/lib" "$package" || exit 1
done
Rscript --vanilla dev/batch-benchmark/test-combined.R --installed
python3 dev/batch-benchmark/run-combined.py > "$work/results.csv"
```

I used seed 63 for a random ordering of the integers from 1 through
the study size. I treated the first 25 units of each successive group
of 50. CMRSS drew 250 of 500 under complete randomization. In riposte
we preserved the treated count in each group. I used seeds 901, 902
and 903 for the draws. I varied which method ran first.

Each run starts a fresh R process with one BLAS thread. I timed
score preparation through the combined p-value after a small warmup.
`scoring` includes drawing and computing all sums. `combining`
includes carrying digits and computing the p-value in CMRSS.
In riposte I timed each combination separately on the shared table.
`total` includes the shared time plus one combination. Summing the
five totals would count the shared work five times. `peak_mib` is
the peak resident memory of the entire process from `wait4()`,
including startup, warmup, all combinations and output.

For each pair of runs I compared the bytes of the saved sums, final
random number state and p-values. I recorded their SHA-256 digest in
[the laptop results](combined-laptop.csv) and
[the Koelsch results](combined-koelsch.csv). To check the digests
across machines and reproduce the medians from the saved files, run
`Rscript --vanilla dev/batch-benchmark/summarize-combined.R`.

# Comparing the installed R and C++ samplers

I used fastRI 0.0.0.9004 with R 4.6.2 on the laptop and Koelsch.
Apple clang 21 and GCC 15.3 respectively compiled the package at
`-O2`. To reproduce the measurements from the repository root, use
a fresh library on each machine.

```sh
work=$(mktemp -d)
mkdir "$work/lib"
export R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R CMD INSTALL --preclean --library="$work/lib" .
Rscript --vanilla dev/batch-benchmark/compiled.R > "$work/times.csv"
```

I used 100,000 distinct integer outcomes in random order with seed 63.
We treated the first 25 of each successive group of 50. In one test
we drew 50,000 treated units from the full sample. In the other we
drew 25 independently within each group of 50.

Each measured call includes preparing the generator, drawing batches,
computing treated sums in R with `crossprod()` and calculating the
upper-tail p-value. We drew ten assignments per batch with the default
limit of one million numbers. We timed one run per setting after a
two-draw warm-up. For 1,000 draws we timed R first. For 10,000 draws
we timed C++ first. We used seed 901 for each run.

In [compiled-laptop.csv](compiled-laptop.csv) and
[compiled-koelsch.csv](compiled-koelsch.csv), `hits` gives the number
of simulated sums at least as large as observed. We used
`(hits + 1) / (draws + 1)`. The two samplers need not give the same
simulated p-value. Compare the same sampler, design and draw count
across machines to check reproducibility.

## Earlier batch sizes for complete randomization

The two sets of measurements used Koelsch, Debian Linux on x86_64,
R 4.6.1 and OpenBLAS 0.3.34 with one thread per process. The R files
in fastperm run directly. The only external R source needed is
`R/whole_numbers.R` from RIQITE at commit
`9fb3074c022c9937b2207caf4ced769e716065ee`. The scripts look for
`../RIQITE/R` from the fastperm root unless RIQITE_R names another
directory. The Linux kernel supplies peak resident memory via
`/proc/self/status`. The shell scripts use GNU utilities.

## Reproducing the timings

From the fastperm root in a fresh working directory on Linux, these
commands create a runs directory and two CSV files. The summary scripts
read the files from the current directory.

```sh
bash dev/batch-benchmark/run.sh
bash dev/batch-benchmark/confirm.sh
Rscript --vanilla dev/batch-benchmark/summarize.R
Rscript --vanilla dev/batch-benchmark/confirm.R
```

To check the saved results without rerunning the benchmarks, the
commands from the fastperm root are

```sh
cd dev/batch-benchmark
Rscript --vanilla summarize.R
Rscript --vanilla confirm.R
```

## What each row measures

For each of 1,000, 10,000, 100,000 and 1,000,000 units, we treated
half and generated 20 million matrix entries. Dividing by the number
of units gives 20,000, 2,000, 200 and 20 draws respectively. Holding
the number of entries fixed makes these timings useful for comparing
batch sizes within each design. The 20 draws at a million units would
give little precision for estimating a small tail probability.

Each row in results.csv or confirmation.csv comes from a fresh R process.
The elapsed seconds exclude R startup, a short warmup and the checks
on the results. Peak resident memory includes startup and warmup and is
measured in MiB (1,048,576 bytes). The worker reads the peak before
writing the results. R can retain allocated memory after discarding
a batch, so peak memory need not increase with every step in batch size.

- For `draw` we generated the assignments and discarded them.
- For `direct` we also computed Wilcoxon rank sums with `crossprod()`.
- For `whole` we computed those same sums with RIQITE's `whole_scores()`
  and `whole_sums()`, including their checks of the assignment matrix.

Both scoring methods retained one sum per draw. For the observed
assignment we treated the units with even ranks. We counted the observed
assignment once alongside the random draws in the upper tail. These
calculations time one univariate test, excluding the other operations
that CMRSS and RIQITE use to test hypotheses about individual effects.

The first run used six concurrent workers in random job order. With
16, 11, 8 and 5 batch sizes, three methods and three seeds (1701--1703),
we ran (16 + 11 + 8 + 5) x 3 x 3 = 360 jobs. The second run compared
two budgets with four concurrent workers and five new seeds
(1704--1708), for 4 x 2 x 2 x 5 = 80 jobs. Compare timings within a
run because the two runs used different numbers of workers.

The scripts compare the MD5 checksums of the final random-number
state and, for scored runs, the ordered rank sums and p-value at each
sample size and seed. The summary files give medians, ranges of
elapsed time and maximum observed memory. In summary.csv, relative
is the median time divided by the smallest median for the same
method and number of units.
