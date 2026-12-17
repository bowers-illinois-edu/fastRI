# Experiments with one outcome

The code in this directory is outside the installed package. Run
from the repository root with Rcpp and a C++ compiler. The timing
script also uses libcoin and the earlier tests with ../RItools.

```sh
for f in dev/outcome-tests/test-*.R; do
  Rscript --vanilla "$f" || exit 1
done
for n in 10000 100000; do
  OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla dev/outcome-tests/timing.R "$n"
done
```

## Outcomes recorded to a known number of decimal places

Use `whole_units(y, digits)` when the test statistic sums measurements
recorded in fixed decimal units. Supply the original measurements and
the number of decimal places in the recording protocol. If you recorded
dollars to the cent, use `digits = 2` even when R prints 1.20 as 1.2.
If you already have whole cents, you can use those directly.

```r
source("dev/outcome-tests/direct.R")
whole_units(c(0.29, 1.20, 3.05), digits = 2)
# 29 120 305

# For outcomes recorded in tenths, convert once before drawing.
y <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)
tenths <- whole_units(y, digits = 1)
z <- as.numeric(1:8 %in% c(4, 5, 7, 8))
block <- rep(1, 8)
source("dev/outcome-tests/run-test.R")
set.seed(901)
direct <- run_test("direct", z, block, tenths, 10000)
set.seed(901)
matrix_test <- run_test("matrix", z, block, tenths, 10000)
stopifnot(identical(direct$tail, matrix_test$tail))
direct$p
# 0.0569943
```

Use the converted vector for both observed and simulated sums.
Multiplying all sums by the same positive number preserves their
ordering. To report a sum in the original units, divide by
`10^digits` after computing the p-value.

The helper accepts a finite numeric vector and a whole number of
decimal places from 0 to 22. It checks that dividing the whole numbers
by `10^digits` recovers every input. It stops if R cannot distinguish
adjacent units or if the positive or negative totals reach 2^53 in
magnitude. This conservative check covers every possible subset.

If you do not know the recording precision, leave the vector unchanged.
Choosing digits from a printed table can erase genuine differences.
This helper cannot recover precision lost in earlier calculations.
For rank tests use the score formula where possible. Converting raw
outcomes to cents cannot make computed rank scores exact.

## Choosing what to return

With a linear statistic we can sum the treated scores as we draw.
For a statistic such as a difference in medians we can request the
assignments and apply our own function. In this six-unit example all
1,000 assignments fit in a single batch. For a larger study we call
the generator repeatedly until it returns NULL.

```r
source("dev/outcome-tests/direct.R")
block <- rep(3:1, 2)
z <- rep(c(1, 0), each = 3)
y <- c(5, 2, 8, 1, 3, 4)

# For a treated sum, use the observed value computed in block order.
set.seed(901)
sums <- direct_batches(z, block, y, 1000)
p <- (1 + sum(sums() >= attr(sums, "observed"))) / 1001

# For a difference in medians, use the same assignments as above.
set.seed(901)
assignments <- subset_batches(z, block, 1000)
difference <- function(a) {
  median(y[a == 1]) - median(y[a == 0])
}
statistics <- apply(assignments(), 2, difference)
p_median <- (1 + sum(statistics >= difference(z))) / 1001
```

## Two samplers for designs with half treated

See [the results](../../docs/complete-sampler.md) and the
[permutation memo](../../docs/permutations.md). The default sampler
preserves earlier seeded draws. Use `sampler = "fair_bits"` to try
the alternative in every block with exactly half treated. With
unequal counts we use the default in that block. Neither option
requires a new package dependency.

```r
source("dev/outcome-tests/direct.R")
z <- rep(0:1, 500)
block <- rep(1, length(z))
y <- seq_along(z)
set.seed(901)
draw <- subset_batches(z, block, 1000, sampler = "fair_bits")
Z <- draw()
set.seed(901)
score <- direct_batches(z, block, y, 1000, sampler = "fair_bits")
sums <- score()
stopifnot(identical(sums, drop(crossprod(y, Z))))
(1 + sum(sums >= attr(score, "observed"))) / (1 + length(sums))
```

We timed both samplers after warming up each method. The generation
runs discard the matrix after each batch. The matrix tests score
each batch with `crossprod()`. The direct tests sum during sampling.
We retained all simulated scores to compare tail decisions after timing.
The raw results are in balanced-laptop.csv and balanced-koelsch.csv.

```sh
export PKG_CXXFLAGS=-O2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla dev/outcome-tests/test-fair-bits.R
Rscript --vanilla dev/outcome-tests/time-balanced.R > balanced.csv
Rscript --vanilla -e 'd <- read.csv("balanced.csv"); print(aggregate(seconds ~ design + draws + sampler + method, d, median))'
```

## Drawing assignments with the default sampler

For the 100,000-unit complete design, we also timed generating and
discarding matrices without scoring. We took the median over seeds
901, 902 and 903. Each batch held ten columns. We checked the
dimensions of every batch during timing. We excluded compilation.
The files generation-laptop.csv and generation-koelsch.csv contain
the times for the current sampler before trying the alternative in
`docs/complete-sampler.md`.

```sh
export PKG_CXXFLAGS=-O2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla dev/outcome-tests/test-fair-bits.R --reference-only
Rscript --vanilla dev/outcome-tests/time-generation.R > generation.csv
```

The sampler takes the observed assignment and block labels. For complete
randomization we give every row the same label. In varying blocks of up
to 56 units we draw a uniform integer between zero and the number of
subsets minus one. The decoder uses groups of up to ten rows. If
we have 50 rows and 25 treated, the first group can have k treated
in choose(10, k) ways. For each choice we can complete the block in
choose(40, 25 - k) ways. We allocate that many consecutive integers
to each choice. Integer division and the remainder give us the choice
and the number for the remaining rows. We repeat until no rows remain.

Through 56 units R can store every subset number exactly. In larger
blocks we choose one row uniformly from the remaining rows at each
step until we have enough treated units. We skip fixed blocks when
drawing random numbers. We process treated outcomes in block order
to preserve ties when the same assignment recurs. Memory and R's
matrix dimensions limit the number of units.

See `docs/benchmark-machines.md` for the complete and blocked designs.
The earlier timing files below cover blocks of 50 only.

## Averaging over reversals

```r
source("dev/outcome-tests/subsets.R")
source("dev/outcome-tests/reversals.R")
block <- rep(1:4, 2)
z <- c(1, 1, 0, 1, 0, 0, 1, 0)
y <- c(2, 4, 6, 8, 0, 0, 0, 0)
group <- rep(c(1, 1, 2, 2), 2)
set.seed(901)
draw <- subset_batches(z, block, 1000, 100)
q <- unlist(replicate(10, {
  reversal_tail(z, block, y, draw(), group, "upper")
}, simplify = FALSE))
mean(q)
```

The groups must consist of whole blocks. We assume independent
uniform assignment with half treated in each block. Use only a few
groups because each additional group doubles the number of sign
patterns. The function returns one contribution per original draw.
At a fixed number of draws their average estimates the exact tail
probability. We have not established a test based on this average.
For the squared statistic we compare absolute values. We include
ties using >=. Reordering decimal sums can affect near ties.

## Stopping logic

inspect_intervals() takes a vector of contributions and a matrix
whose two columns give lower and upper endpoints after each draw.
It returns the first decision for which the entire interval lies
strictly above or below the cutoff. If no interval qualifies it
returns unresolved. It inspects supplied data only. It does not
construct intervals, interrupt a generator or return a test p-value.

## Timing

We timed a one-sided difference in means with one simulated outcome
and 25 treated per block of 50. With fixed group sizes, the treated
sum orders assignments in the same way as the difference in means.
The rank and shuffle methods use the same R scoring and include the
observed assignment once. For libcoin we used its scalar greater test
and its own Monte Carlo convention. The draws differ by method.
Each timing includes setup through the p-value. Compilation, input
data generation, reversal averaging and sequential stopping are
excluded. In timing-laptop.csv, rank is the new sampler and shuffle
is the earlier one. These are separate from the earlier comparisons
with five covariates.

## Timing assignment generation separately

Run these commands from the repository root with libcoin 1.0-13.

```sh
Rscript --vanilla dev/outcome-tests/test-direct.R
Rscript --vanilla dev/outcome-tests/profile-stages.R
```

In stage-times.csv, generate includes setup and the observed sum.
It omits scoring the simulated assignments. The complete run uses
the same draws and computes the upper-tail p-value. We timed libcoin
separately using its own draws. See docs/libcoin-source.md.

## Direct treated sums

The direct and matrix versions share the same random draws and the
same mapping from each integer to a subset. For direct sums we copy
the outcome vector into block order once. We then accumulate treated
outcomes as we decode each subset. The benchmark keeps one sum per
draw to compare the two methods outside the timed calculation.
It checks the sums, every upper-tail comparison and the final state
of R's random number generator. We time libcoin's scalar greater test
on its own draws. We rotate the order of the three methods.

I used R 4.6.2, Apple clang 21.0.0 and libcoin 1.0-13 on arm64.
The original direct-local.csv and direct-O2.csv predate the fix for
ties. The former used the old laptop settings without C++ optimization.
The latter used -O2 for both builds.

For direct-fixed-laptop.csv I used the installed libcoin and restored
R's default -O2 on the laptop. For direct-fixed-O2.csv I used the
temporary build of libcoin from source. Both make targets request
-O2 for the C++ prototypes. The installed fastRI package is pure R.
The following commands leave the user's R settings untouched.
The libcoin source in ~/src/libcoin is the CRAN mirror at tag 1.0-13.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
make test-prototypes
make benchmark-direct > direct-fixed-laptop.csv

work=$(mktemp -d)
mkdir "$work/lib"
cp -R ~/src/libcoin "$work/libcoin"
printf 'CFLAGS = -O2\nCXXFLAGS = -O2\n' > "$work/Makevars"
# On this laptop the Fortran libraries listed by R are missing.
# libcoin links against R's BLAS and LAPACK without these flags.
# Omit this line on systems with the Fortran libraries installed.
echo 'FLIBS =' >> "$work/Makevars"
R_MAKEVARS_USER="$work/Makevars" R CMD INSTALL --preclean -l "$work/lib" "$work/libcoin"
R_MAKEVARS_USER="$work/Makevars" R_LIBS="$work/lib" \
  make benchmark-direct > direct-fixed-O2.csv
```

The benchmark uses continuous outcomes. See docs/direct-sums.md for
the separate tests of ties in dev/outcome-tests/test-direct-ties.R.
