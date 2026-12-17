# Drawing the smaller group in fastRI

The [patch](smaller.patch) applies only to a temporary copy of
`src/assignment_batch.cpp`. For strata above 56 units with a treated
majority, we draw the controls uniformly without replacement.
Each time we select a control, we replace it in the pool with the
last available unit and shorten the pool by one. We add only the
scores of the units left in the pool. This preserves ties even
when R would round the sum across both groups.

We tested the prototype in a separate library. The package now
offers [the same draws](#checking-the-package-option) with
`sampler = "cpp_smaller"`. The original patch applies to the
source at commit `4575757`.

## Build and test

I used R 4.6.2 and Apple clang 21 on the laptop. The C++ source
before the patch matches commit `4575757`. The checkout also
contains the [strata fix](../../docs/numeric-block-labels.md).

From the fastRI root I can repeat the private test with these commands.

```sh
set -eu
work=$(mktemp -d)
mkdir -p "$work/source/dev/smaller-group" "$work/private"
git archive 4575757 R man DESCRIPTION NAMESPACE LICENSE src | tar -x -C "$work/source"
cp dev/smaller-group/build.sh dev/smaller-group/smaller.patch "$work/source/dev/smaller-group/"
(cd "$work/source" && PKG_CXXFLAGS=-O2 sh dev/smaller-group/build.sh "$work/private")
R_LIBS="$work/private/lib" TESTTHAT_EDITION=3 Rscript --vanilla -e '
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
testthat::test_file("dev/smaller-group/test-smaller-group.R",
                    reporter = "summary", stop_on_failure = TRUE)'
```

## Which draws change

The [new tests](test-smaller-group.R) require the same draws as
sampling the smaller group in R. We also ran the existing tests
unchanged against both builds.

| Expectations met | Current fastRI | Private build |
| --- | ---: | ---: |
| Existing package tests | 715 of 715 | 711 of 715 |
| Tests for drawing the smaller group | 18 of 54 | 54 of 54 |

The four differences in the package tests are in
[`test-cpp-pairs.R`](../../tests/testthat/test-cpp-pairs.R#L254-L275).
At seed 907 we draw a pair, then treat 10 of 100 and 90 of 100.
The original sampler selects 90 treated units in the last stratum.
In the private build we select 10 controls. We therefore also
change the random numbers available for later assignments.

I checked all 37 assignments independently in R using the same
seed. For the last stratum I drew `controls <- sample.int(100, 10)`
and used `!(1:100 %in% controls)` as the treatment labels.
The private build reproduced the assignments, the treated sums
and R's final random number state for both calls.

## Ties

In the [large integer example](../../docs/assignment-theory.md),
we treat the unit with the largest score with probability $90/100$.
The exact upper tail at the maximum is therefore $0.9$.
With seed 345, 884 of 1,000 draws tied the observed maximum.
Adding the observation once gives $(884+1)/(1000+1) = 0.8841$
after rounding. Negating the scores gave the same lower-tail
p-value.

## Checking the package option

We kept the original prototype tests intact. For the public option
we repeated the checks with a copy of the script. The prototype
offered two ways to draw pairs. We kept the one that uses one bit
per pair because `cpp_smaller` always uses that method.
The public option met all 40 applicable expectations on both machines,
including the comparison of all $57 \times 56 = 3192$ ordered choices
of two controls.

From the fastRI root we can run the comparison in a fresh library.

```sh
set -eu
work=$(mktemp -d)
mkdir "$work/lib" "$work/package" "$work/package/src"
cp -R R man DESCRIPTION NAMESPACE LICENSE "$work/package/"
cp src/*.cpp src/*.h "$work/package/src/"
PKG_CXXFLAGS=-O2 R CMD INSTALL --preclean --library="$work/lib" "$work/package"
export R_LIBS="$work/lib" TESTTHAT_EDITION=3
sed -e 's/for (sampler in c("cpp", "cpp_pairs"))/for (sampler in "cpp_smaller")/' \
    -e 's/"cpp_pairs"/"cpp_smaller"/g' -e 's/"cpp"/"cpp_smaller"/g' \
    dev/smaller-group/test-smaller-group.R > "$work/test-public.R"
Rscript --vanilla -e 'testthat::test_file(commandArgs(TRUE)[1], reporter="summary", stop_on_failure=TRUE)' "$work/test-public.R"
```

On Koelsch we used the [original script](timing/worker.R) with
only the sampler changed. We repeated all four designs at 10,000
units and all three stratified designs at 100,000 units. We used
seed 901 and 10,000 assignments for each. We compared the observed
statistic, tail counts, ties and p-values. We also compared SHA-256
hashes of the ordered sums with R's final random number state and
of the final state alone. For each design and study
size we reproduced every quantity and both hashes.

For example, in the study without pairs at 100,000 units we again
found 5,836 sums at least as large as the observed sum, including
24 ties. We obtained $(5836+1)/(10000+1)=0.5836$ after rounding.
With the library above we can reproduce this comparison to the
[stored results](timing/koelsch-large.csv) using R 4.6.2 and libcoin
1.0-13. The last two fields of the stored row give the two hashes.

```sh
sed 's/^sampler <- if (npairs > 0).*/sampler <- "cpp_smaller"/' \
    dev/smaller-group/timing/worker.R > "$work/worker.R"
Rscript --vanilla "$work/worker.R" smaller other 100000 10000 901 "$work/public" test
cat "$work/public.csv"
shasum -a 256 "$work/public.rds" "$work/public.rng"
grep '^100000,other,10000,901,test,smaller,' dev/smaller-group/timing/koelsch-large.csv
```
