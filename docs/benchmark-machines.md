# Full permutation tests on the laptop and Koelsch

These comparisons predate the optional C++ sampler for designs
with half treated. See [the new timings](complete-sampler.md) for
the comparison of both C++ samplers with libcoin.

For a difference in medians in ri2, I would use the public fastRI
functions with `storage = "integer"`. On both machines ri2 finished
sooner with these assignments than with randomizr in all three designs
at both draw counts. For a treated sum, the C++ prototype took less
time than libcoin in blocks of 50. Under complete randomization libcoin
took less time.

Each entry below is the median elapsed time in seconds for three seeds.
I rotated the order of methods. I timed assignment generation through
the upper-tail p-value. I excluded compilation, data preparation and
checks of the results.

I recorded these times before the two R fixes in
`docs/assignment-interface.md`. Every block had both treated and
control units. The largest number of block choices for the R
generator was 500 pairs x 10,000 draws = 5,000,000, within R's
integer range. The C++ prototype did not change.

## Difference in medians in ri2

I assigned 500 of 1,000 units to treatment. In blocks I treated 25 of
50. In pairs I treated one of two. I supplied ri2 with a matching
declaration and one full integer matrix per run. Only the C++ prototype
needed conversion from doubles. I included conversion time.

| Machine | Design | Draws | randomizr | fastRI in R | C++ prototype |
| --- | --- | ---: | ---: | ---: | ---: |
| Laptop | Complete | 1,000 | 0.153 | 0.105 | 0.101 |
| Laptop | Blocks of 50 | 1,000 | 0.166 | 0.141 | 0.090 |
| Laptop | Pairs | 1,000 | 0.172 | 0.098 | 0.099 |
| Laptop | Complete | 10,000 | 1.543 | 0.999 | 1.030 |
| Laptop | Blocks of 50 | 10,000 | 1.784 | 1.441 | 0.938 |
| Laptop | Pairs | 10,000 | 1.624 | 0.962 | 0.991 |
| Koelsch | Complete | 1,000 | 0.547 | 0.392 | 0.388 |
| Koelsch | Blocks of 50 | 1,000 | 0.578 | 0.508 | 0.368 |
| Koelsch | Pairs | 1,000 | 0.545 | 0.328 | 0.343 |
| Koelsch | Complete | 10,000 | 5.738 | 3.844 | 3.840 |
| Koelsch | Blocks of 50 | 10,000 | 5.366 | 5.052 | 3.637 |
| Koelsch | Pairs | 10,000 | 5.299 | 3.340 | 3.622 |

For seeds 701 through 703 I checked every simulated difference in
medians against the middle two outcomes in each arm. I also recomputed
each upper-tail p-value using ri2's rule for ties.

## Treated sum with 100,000 units

I assigned half the units to treatment. In the matrix calculation
I generated assignments in batches and used `crossprod()`. In the
direct calculation I summed treated outcomes in C++ during each draw.
Both calculations use the prototype in `dev/outcome-tests/`.

| Machine | Design | Draws | libcoin | C++ matrix | C++ direct |
| --- | --- | ---: | ---: | ---: | ---: |
| Laptop | Complete | 1,000 | 0.428 | 1.402 | 1.302 |
| Laptop | Blocks of 50 | 1,000 | 0.569 | 0.346 | 0.170 |
| Laptop | Complete | 10,000 | 4.267 | 13.960 | 13.040 |
| Laptop | Blocks of 50 | 10,000 | 5.693 | 3.464 | 1.675 |
| Koelsch | Complete | 1,000 | 1.278 | 3.474 | 2.958 |
| Koelsch | Blocks of 50 | 1,000 | 1.027 | 0.949 | 0.495 |
| Koelsch | Complete | 10,000 | 12.713 | 34.780 | 29.321 |
| Koelsch | Blocks of 50 | 10,000 | 10.164 | 9.417 | 4.830 |

With blocks of 50 we select one subset number per block, or
100,000 / 50 = 2,000 selections per assignment. Under complete
randomization we select 50,000 rows one by one. Computing the sum
directly still requires all 50,000 selections.

For seeds 901 through 903 the two C++ calculations agreed on every
upper-tail comparison and the final random number state. I included
the observation once in addition to the simulated draws. I timed
libcoin's scalar greater test on its own draws with its own p-value
convention. I used continuous outcomes. See `docs/decimal-ties.md`
for limitations with tied decimal scores.

## Reproducing the comparisons

I used R 4.6.2, Rcpp, randomizr 2.0.1, libcoin 1.0-13 and the local
ri2 0.5.1 checkout at af0c7ea. I used Apple clang on the arm64 laptop
and GCC on Koelsch. From the package root with those libraries available,
I ran the following commands on each machine.

```sh
export PKG_CXXFLAGS=-O2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla dev/outcome-tests/test-large-blocks.R
Rscript --vanilla dev/ri2-benchmark/generators.R --integer > generators.csv
Rscript --vanilla dev/outcome-tests/time-direct.R > direct.csv
```

I saved the two machines' files as `integer-laptop.csv` and
`integer-koelsch.csv` in `dev/ri2-benchmark/` and as `large-laptop.csv`
and `large-koelsch.csv` in `dev/outcome-tests/`. The latter files also
include 10,000 units. For the same method, design, study size, draw
count and seed, all 54 ri2 and 72 treated-sum p-values agreed across
machines at the precision recorded.

```r
for (host in c("laptop", "koelsch")) {
  ri <- read.csv(sprintf("dev/ri2-benchmark/integer-%s.csv", host))
  totals <- read.csv(sprintf("dev/outcome-tests/large-%s.csv", host))
  print(aggregate(cbind(generated, elapsed) ~ design + draws + method, ri, median))
  print(aggregate(seconds ~ design + units + draws + method, totals, median))
}
```
