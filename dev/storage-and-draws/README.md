# Comparing storage and assignment sampling, December 16, 2026

We asked two separate questions. When does fastRI compute a single
exact upper tail faster with two arrays? How quickly does fastRI
return treatment labels or compute a test from sampled assignments?
We report the results in [the comparison](../../docs/storage-and-draws.md).

## Repeating the runs

We used R 4.6.2, fastRI 0.0.0.9006, testthat, libcoin 1.0-13 and
Python 3 on macOS and Linux. We used the laptop installation from
`devtools::check()` and the [previous Koelsch build](../exact-coin/README.md).
We verified all 20 files under R and src in both source archives
against this checkout. The laptop build included the vignette. We omitted it in the
Koelsch build.

We can run the following from the fastRI root on each machine.
We use a fresh directory to preserve the archived measurements.
On Koelsch we first activate the mambaR461 environment.

```sh
set -eu
root="$PWD"
work=$(mktemp -d)
mkdir "$work/lib"
cd "$work"
R CMD build --no-build-vignettes "$root"
R CMD INSTALL --preclean --library="$work/lib" fastRI_*.tar.gz
export R_LIBS="$work/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
cd "$root/dev/storage-and-draws"
Rscript --vanilla test-budgets.R
Rscript --vanilla test-labels.R
python3 run-sampling.py "$work/results"
Rscript --vanilla storage.R "$work/results"
python3 run-sampling.py "$work/results" sums
echo "$work/results"
```

To summarize a new run, we copy the two results directories under the
names `laptop` and `koelsch` into a fresh directory with `summarize.R`.
To verify the saved results, we run the same command from this directory.

```sh
Rscript --vanilla summarize.R
```

## Exact upper tails

[storage.R](storage.R) compares sums of treated ranks under complete
randomization with half treated. We check every answer against the
inclusive upper tail from R's Wilcoxon probabilities. We add those
probabilities directly so that small tails remain positive.

For each example we tested limits of 0, 2, 8, 16, 32 and 64 MiB.
We recorded which method fastRI used and how many bytes it reserved
for the arrays in `budgets.csv`. A larger limit leaves the allocation
unchanged once the arrays fit. We therefore timed the map at zero and
the arrays at 64 MiB. We alternated the order across six batches.
We chose calls per batch separately for each method from a pilot.
In `storage.csv` the elapsed and CPU times cover a batch. We report
medians of milliseconds per call in [storage-summary.csv](storage-summary.csv).

In the 128-unit trial, `loss` is the difference between the highest
attainable rank sum and the observed one. In the 64-unit trial we
multiplied every rank by `scale`. There `loss` stays in original
rank units. The distance in score units is `scale * loss`.
In a separate calculation we increased `max_states` by factors of
two until fastRI returned the correct p-value. We then searched
between the last failure and the first success for the smallest
limit that worked. We report that number as `states`. We did not
include the search in the timings.

## Sampled assignments

We used the [earlier designs and scores](../smaller-group/range/README.md)
with 10,000 units. The eight completely randomized designs have
1%, 10%, 40%, 48%, 50%, 52%, 60% or 90% treated. The ninth
design has 5,280 treated. We repeated groups of seven strata 20
times. The group sizes are 2, 57, 61, 100, 80, 100 and 100.
The corresponding treated counts are 1, 26, 33, 45, 64, 55 and 40.

We used seeds 901 through 903 with R's Mersenne-Twister and Rejection
sampling. With each seed the first 1,000 draws are the beginning of
the 10,000 draws. We timed each entire request and report medians
over seeds in [draws-summary.csv](draws-summary.csv).

| Task | What we timed |
|---|---|
| R, cpp_auto, cpp_smaller | Build a generator and return 0/1 labels in batches of 100 columns. Discard each batch. |
| auto_sums | Return just one treated sum per assignment using cpp_auto. |
| auto_test | Compute the observed sum, draw and score assignments with cpp_auto and compute the inclusive upper-tail p-value. |
| libcoin_test | Compute the same test using the individual-row method in libcoin, including moments and extracting simulated sums. |

We supplied integer scores from -2 to 2. For both tests we counted
ties and added the observed assignment once. We checked every p-value
from the ordered sums. We did not compare estimates from unrelated
random sequences for equality. The libcoin comparison uses the
individual rows. Its [method for repeated scores](../../docs/codeberg.md)
remains to be tested separately.

We timed cpp_smaller separately where its algorithm differs from
cpp_auto. The R comparison uses fastRI's R sampler. We excluded
loading packages, preparing inputs, a five-draw warmup and checking
answers. We ran the sums-only comparison last in separate processes.
Small differences between sums alone and whole tests can reflect
changes in machine load.

We recorded each R process's peak resident memory with `wait4`
in [process-peaks.csv](process-peaks.csv). One process handled
both draw counts and all three seeds for a single design and task.
The repeated peak in the raw rows refers to that one process.

[run-sampling.py](run-sampling.py) starts separate processes to check
the labels for seed 901 and 10,000 draws. We check every stratum
count. For cpp_auto we reconstruct the sums from those labels and
compare their hash with the timed sums. We also compare the saved
random states and ordered sums across the two machines in
[summarize.R](summarize.R). Equal sums do not identify individual
assignments when several units have equal scores.

## A candidate for 40% and 60% treated

[test-three-bits.R](test-three-bits.R) checks the five-unit reference
distribution. We have not added this method to fastRI.
To repeat the calculation of expected calls to R's uniform integer
generator for 4,000 treated out of 10,000, we used the [existing
calculation](../smaller-group/near-balance/expected.R). We changed
the initial probability and the number of 30-bit words per group. For 10,000 units we need
$\lceil 10000/30 \rceil = 334$ groups. Each time we need to add one
mark among $c$ unmarked units we expect $10000/c$ uniform proposals.
For removals we use the number marked instead. We averaged the total
over starting counts using the binomial probabilities.

```sh
Rscript --vanilla test-three-bits.R
sed -e 's/0\.5/3\/8/g' -e 's/ceiling(n\/30)/3 * ceiling(n\/30)/' \
    -e 's/for (m in c(1000,.*$/for (m in c(4000)) {/' \
    ../smaller-group/near-balance/expected.R | Rscript --vanilla -
```

