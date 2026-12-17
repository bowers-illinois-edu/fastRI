# Supplying ri2 with batches of assignments

This comparison exercises the public conduct_ri() function from the
local jwbowers/ri2 checkout at af0c7ead5a0d1aa886e581fa5ca86e19aad183aa
(version 0.5.1). I used randomizr 2.0.1, R 4.6.2 and Python 3 on macOS.
Neither package needs changes for this comparison.

```sh
lib=$(mktemp -d)
R CMD INSTALL -l "$lib" ~/src/ri2
R_LIBS="$lib" python3 dev/ri2-benchmark/laptop.py > dev/ri2-benchmark/laptop.csv
Rscript --vanilla -e 'd <- read.csv("dev/ri2-benchmark/laptop.csv"); print(aggregate(cbind(seconds, peak_MiB) ~ design + draws + size, d, median))'
```

The data have 1,000 units. The outcome is the square root of the unit
number. Even-numbered units received treatment. The two designs assign
500 of 1,000 units or 25 of 50 in each of 20 blocks. We test the sharp
null of no effects with the difference in medians.

For each seed we use the same fastRI generator twice. We supply both
a randomizr declaration and an assignment matrix to ri2. If we supplied
only a matrix, this ri2 checkout would turn it into a new declaration.
We supply either one full matrix or successive batches. At 1,000 draws
we use batches of 333 to exercise a last batch of one. At 10,000 draws
we use the default fastRI batch size of 1,000.

Each run starts a fresh R process. We set the BLAS thread limits to one.
We time drawing assignments through obtaining the upper-tail p-value.
This includes repeating ri2's setup for each batch. It excludes creating
the data and declaration, loading packages and saving results. The
parent records peak resident memory for the whole R process in MiB.
We reverse the order of the two methods for seed 702.

check.R verifies the final random number state, all observed and
simulated statistics in order and the upper, lower and two-sided
summaries. We keep the statistics for all draws. We never average
p-values across batches. Both runs supply fastRI assignments, so
the comparison measures batching and does not compare the speed
of fastRI and randomizr generators.

## Comparing generators

See `docs/benchmark-machines.md` for the laptop and Koelsch runs.
The original laptop files below predate the large-block sampler
and direct integer output. The current script includes the prototype
for complete randomization. The R generator now supplies integers
directly when we specify `--integer`.

The generator experiment is separate from the memory experiment.
We give ri2 one full matrix in every run. We include the cost of
building that matrix and run through summary() for the upper tail.
We recorded the time when the matrix was ready. The remaining time
includes imputation, scoring and the ri2 summary.

Run from the fastRI root with the same ri2 checkout and library as
above, Rcpp and a C++ compiler. We used R 4.6.2 and Apple clang 21
with -O2. We timed each method separately, after a warmup, with
seeds 701, 702 and 703. We rotate method order within each design.
We exclude compilation, data and declaration construction, validation
and the garbage collection before each trial.

```sh
export R_LIBS="$lib" PKG_CXXFLAGS=-O2
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
d=dev/ri2-benchmark
Rscript --vanilla "$d/check-interface.R"
Rscript --vanilla "$d/generators.R" --integer > "$d/generators-integer.csv"
Rscript --vanilla "$d/generators.R" > "$d/generators.csv"
Rscript --vanilla "$d/storage.R" > "$d/storage.csv"
(cd "$d" && Rscript --vanilla summarize-generators.R)
```

We use the same outcomes and difference in medians as in trial.R.
We include 500 pairs with one treated per pair in addition to the
two earlier designs. In every case the number of legal assignments
exceeds the requested number of draws, so randomizr samples.

- randomizr uses obtain_permutation_matrix(), as in the custom
  statistic method of the local ri2 checkout.
- fastRI uses the R generators with batch size equal to
  the number of draws. One block gives complete randomization.
- prototype uses the C++ subset decoder from dev/outcome-tests/.
  The original version accepted blocks of at most 56 units, so we
  omitted it for complete randomization on 1,000 units in that run.

In the original integer run we converted each fastRI matrix to integer
before passing it to ri2. We included conversion time. randomizr produces
integers in both runs. Matrix bytes describe the returned object
only. See laptop.csv for the earlier peak memory experiment.

We check every column for binary entries and treated counts. For
seed 701 we also reproduce ri2's default call with randomizr, including
the final random number state. In the integer run we independently
compute all differences in medians and upper-tail p-values. We compare
p-values across storage runs for each generator. Different generators
can give different assignments for the same seed.

The separate storage.R diagnostic uses the same fastRI assignments
twice. It times the treatment label lookup in switching_equation(),
the full imputation step and ri2 scoring with and without imputation.
These times overlap. We can omit imputation in this diagnostic only
because the sharp hypothesis says treatment has no effect.

check-interface.R uses interleaved pairs, factor labels, a nonzero
sharp effect, a repeated column and a last batch of one column.
It compares every simulated statistic and all three p-value summaries.
