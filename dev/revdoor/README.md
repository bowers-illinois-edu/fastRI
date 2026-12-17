# Checking revdoor independently of fastRI

I tested Daniel Steinberg's [revdoor 1.0.4](https://github.com/dstein64/revdoor/blob/7f4c471bf1d269da97df6d0bb3d1005d47289395/revdoor.hpp)
on the laptop and Koelsch. The upstream header contains the MIT license.
The standalone tests below use a temporary copy of the upstream header.
The fastRI package now includes a copy in `src/`. See [the credits](../../docs/credits.md)
for the formatting changes.

From the repository root, the following commands reproduce the test.

```sh
work=$(mktemp -d)
revision=7f4c471bf1d269da97df6d0bb3d1005d47289395
curl -fLsS "https://raw.githubusercontent.com/dstein64/revdoor/$revision/revdoor.hpp" \
  -o "$work/revdoor.hpp"
echo "e2980cb9c541860b799974a1215d90cd06672549643f44dc5e9ab45746dd9f14  $work/revdoor.hpp" \
  | shasum -a 256 -c - &&
c++ -std=c++11 -Wall -Wextra -O2 -I"$work" dev/revdoor/test-revdoor.cpp \
  -o "$work/test-revdoor" &&
"$work/test-revdoor"
```

The test compares each subset against a set built with
`std::next_permutation` on binary labels. We retain the small reference
sets only for verification. The test checks both the initial subset
and every change against the generator's state. We check sums with
negative and tied scores, the treated range and both one-sided tails.
The decimal diagnostic reports disagreements by assignment. It requires
the integer reference to give 4/70 before perturbing the data and
3/70 after perturbing them, in either row order.

I used Apple clang 21 on the laptop and GCC 15 on Koelsch.
The laptop run with undefined behavior checks enabled also completed
without diagnostics. See [the investigation](../../docs/revdoor.md)
for the results. This test does extra work at each step to check the
results. Its running time would overstate the time needed to enumerate
and score the assignments.

## Exact p-values in the two local packages

From the fastperm root I ran the reference tests on the laptop and
Koelsch with RIQITE 1.0.2 (`9fb3074`) and CMRSS 0.2.24 (`5a42ef2`).
The script loads R sources from `../RIQITE` and `../CMRSS_jake` with
`pkgload`. It also needs `testthat` and the packages' dependencies.

```sh
Rscript --vanilla dev/revdoor/test-exact.R --reference-only
```

I checked the upper tail for Stephenson scores in RIQITE and the
combined Wilcoxon and Stephenson test in CMRSS. In each case we
test whether the largest individual effect is at most zero. I used
distinct outcomes but allowed ties in the rank sums. For the small
examples I independently enumerated all binary vectors with the
observed number treated. For 100 units I used the result verified
with `gmp` in CMRSS's `tests/testthat/test-whole-number-cre.R`.

## Timing the installed function

I installed fastRI 0.0.0.9003 in a temporary library on each machine.
Apple clang 21 on the laptop and GCC 15 on Koelsch both compiled it
at `-O2`. The following commands reproduce the comparison from the
fastperm root with the sibling packages above.

```sh
work=$(mktemp -d)
mkdir "$work/lib"
export R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R CMD INSTALL --preclean --library="$work/lib" .
Rscript --vanilla dev/revdoor/test-shared.R
Rscript --vanilla dev/revdoor/time-shared.R > "$work/shared.csv"
```

The first script tests the source against both packages. The second
times the installed function in a single R session on each machine.
I ran each version on small balanced and unbalanced designs first.
For each timed comparison I ran garbage collection before starting
the clock. I used the designs and scores below. Each time includes
the work of splitting and recombining scores for the fastRI version.
The script stops if any p-value differs from the independently checked
results in `laptop.csv`. I repeated the runs with `Sys.time()` because
`proc.time()` rounded a sub-millisecond time to zero.

I saved the repetitions in `shared-laptop.csv` and `shared-koelsch.csv`.
This R code gives the median elapsed seconds from the repository root.

```r
for (machine in c("laptop", "koelsch")) {
  path <- sprintf("dev/revdoor/shared-%s.csv", machine)
  runs <- read.csv(path)
  print(machine)
  print(aggregate(seconds ~ package + n + m + engine, runs, median))
}
```

## Timing the earlier Rcpp prototype

Both machines used R 4.6.2 and Rcpp 1.1.2. The prototype uses internal
functions of these two specific package revisions. With the header
directory from the first example, run the following on the laptop.

```sh
bash dev/revdoor/run.sh "$work" laptop
```

On Koelsch use its own header directory and replace `laptop` with
`koelsch`. The script verifies the header, compiles the prototype with
Rcpp and runs the six tests in `test-exact.R` before timing. I got
83 successful assertions on each machine, including the 39 reference
checks. Each machine writes a CSV in its header directory. To compare
new runs, supply the paths of both CSV files to `summarize.R`. Without
arguments it reads the archived results.

```sh
Rscript --vanilla dev/revdoor/summarize.R
```

For each design I used outcomes 1 through n and treated the m highest
even ranks. In RIQITE I used Stephenson scores with s = 10. In CMRSS
I combined those scores with Wilcoxon scores. The two packages test
the same hypothesis with different statistics. Within each package
I compared the same p-value across versions, repetitions and machines.

I ran each version three times in separate R processes with one thread
for the matrix calculations. I reversed the order of the two versions
on the second repetition. Each process loaded both packages and the
compiled prototype. Before timing, I ran one smaller test with 5 of
10 units treated. For 8 of 20 the time therefore includes the first
reversal of treatment labels in RIQITE. When we supply the sums the
timing includes RIQITE subtracting them from the total of all scores.

Elapsed seconds cover score construction, enumeration, summation and
the downstream package's calculation through the p-value. Each process
reports its peak resident memory in MiB from startup through the p-value
using `getrusage`. The column `before_mib` records the peak from startup
through the warm-up. Subtracting the two peaks would miss any memory
the test reused. I report the full peak (`peak_mib`).

For an independent comparison on the laptop I also ran the approved
enumeration tests at the three benchmark sizes. These deliberately
store all binary vectors, so I ran them outside the timing processes.

```sh
export REVDOOR_DIR="$work" PKG_CXXFLAGS=-O2
Rscript --vanilla -e '
source("dev/revdoor/test-exact.R")
for (design in list(c(16, 8), c(20, 8), c(20, 10))) {
  n <- design[1]
  m <- design[2]
  y <- seq_len(n)
  z <- as.numeric(y %in% seq(n, by = -2, length.out = m))
  test_that(paste("independent enumeration with", m, "of", n, "treated"), {
    check_exact(z, y, 10)
  })
}'
```

## Memory and time for the prototype

The table reports median elapsed seconds and peak resident memory in
MiB over three runs per version. Each pair of numbers gives the
package's usual calculation first and the version with revdoor second.
Memory includes R startup and package loading. Time excludes both.

| Machine | Package | Treated | Seconds | Peak MiB |
| --- | --- | ---: | ---: | ---: |
| Laptop | RIQITE | 8 of 16 | 0.045 -> 0.027 | 285 -> 264 |
| Laptop | RIQITE | 8 of 20 | 0.237 -> 0.033 | 418 -> 284 |
| Laptop | RIQITE | 10 of 20 | 0.350 -> 0.031 | 442 -> 276 |
| Laptop | CMRSS | 8 of 16 | 0.062 -> 0.033 | 312 -> 268 |
| Laptop | CMRSS | 8 of 20 | 0.334 -> 0.132 | 442 -> 381 |
| Laptop | CMRSS | 10 of 20 | 0.495 -> 0.187 | 502 -> 388 |
| Koelsch | RIQITE | 8 of 16 | 0.148 -> 0.088 | 257 -> 233 |
| Koelsch | RIQITE | 8 of 20 | 0.783 -> 0.118 | 344 -> 259 |
| Koelsch | RIQITE | 10 of 20 | 0.962 -> 0.112 | 416 -> 251 |
| Koelsch | CMRSS | 8 of 16 | 0.208 -> 0.102 | 285 -> 240 |
| Koelsch | CMRSS | 8 of 20 | 0.943 -> 0.391 | 364 -> 320 |
| Koelsch | CMRSS | 10 of 20 | 1.531 -> 0.691 | 417 -> 323 |

## Which p-values did I compare?

For RIQITE I used Stephenson scores. When we treat fewer than
half the units, RIQITE switches treatment and control and negates the
outcomes. With $Y = 1, \ldots, 6$ and ranks 1 and 5 treated, we
can detect a missed reversal. With $s = 3$, the
scores in rank order are 0, 0, 1, 3, 6 and 10. On the reversed scale
we exclude ranks 6 and 2 from the control sum. Their scores total 10.
Of the 15 possible pairs of ranks, only (3,6), (4,6) and (5,6) have
scores that sum to more than 10. For the other 12 we get a control
sum at least as large as observed, so the p-value is 12/15.

If we switch labels but forget to negate the outcomes, we exclude
ranks 1 and 5. Their scores total 6. We get at most 6 for the
six pairs among ranks 1 through 4 plus (1,5) and (2,5). We would
report 8/15 instead of 12/15.

For CMRSS we take the smaller of the Wilcoxon and Stephenson p-values
for each assignment. The combined p-value is the fraction of assignments
for which that minimum is at most the observed minimum. We can visit
assignments in any order if we keep both sums for each assignment
together. In the small examples I compare the pairs of sums with
those from listing all binary vectors with the required number treated.

## Checking the generator and decimal ties

On both the laptop and Koelsch I tested every design with 3 through
12 units and at least two treated and one control. Across these
55 designs, revdoor visited each of the 8,089 assignments once.
Every updated whole-number sum matched a fresh calculation.

In the [eight-unit example](../../docs/decimal-ties.md) we sum the treated
outcomes. These outcomes are 0.1, 0.2, ..., 0.8. We treated units
4, 5, 7 and 8, so we observed 4 + 5 + 7 + 8 = 24 tenths.
Treating units 3, 6, 7 and 8 also gives 24 tenths. On both machines,
we lost this tie in different row orders depending on how we added
the scores.

| Row order | Whole tenths | Recompute with decimals | Update with decimals |
| --- | ---: | ---: | ---: |
| Original | 4/70 | 3/70 | 4/70 |
| Reversed | 4/70 | 4/70 | 3/70 |

At 0.05 we would reject with 3/70 = 0.0429 and retain the null with
4/70 = 0.0571. I then lowered outcome 3 by $2^{-40}$ to break the
tie. I used units of $1/(10 \times 2^{40})$ for the exact calculation
so the decrease was exactly 10 of those units. All three calculations
gave 3/70 in both row orders.

The generator requires at least two selected units and one unselected
unit. We can list the possible treated units directly when only one
receives treatment, including in matched pairs. A fixed block has one
assignment. Combining blocks requires visiting each combination of
their assignments. I tested complete randomization only.
