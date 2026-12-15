# Whose work are we building on?

## Visiting every assignment

Jake Bowers recalled a function from Mark Fredrickson that returned
the next permutation each time he called it. That recollection prompted
our search for a way to visit every assignment once without storing
them all. We have not identified the particular function Mark used.

For complete randomization with two arms we only need the subset of
treated units. In [revdoor](https://github.com/dstein64/revdoor),
Daniel Steinberg implemented Donald Knuth's Algorithm R from Section
7.2.1.3 of *The Art of Computer Programming*. Each time we advance,
Steinberg's code tells us which unit left treatment and which entered.
We use those two indices to update every rank sum on the same assignment.

The [compiled function](../src/exact_rank_sums.cpp) calls Steinberg's
[MIT-licensed C++ header, version 1.0.4](https://github.com/dstein64/revdoor/blob/7f4c471bf1d269da97df6d0bb3d1005d47289395/revdoor.hpp).
We kept his copyright notice and license in [the bundled header](../src/revdoor.h).
We used the `.h` extension because R flagged `.hpp` during package checks.
We added braces to two conditionals and removed one trailing space.
We used the stored value of `n` when initializing the generator so
the compiler sees that field in use even when assertions are disabled.
We used Rcpp in the [prototype](../dev/revdoor/README.md).
The installed function calls C++ through R's native interface.

## Preserving ties and combining tests

Xinran Li and Luke Miratrix wrote [RIQITE](https://github.com/li-xinran/RIQITE).
In [Jake Bowers's RIQITE branch](https://github.com/jwbowers/RIQITE/blob/9fb3074c022c9937b2207caf4ced769e716065ee/R/whole_numbers.R)
we store a large score in several parts. This lets us distinguish sums
that differ by one even when R would round them to the same number.
In the prototype we update each part separately. RIQITE then carries
digits and compares the sums.

David Kim and Xinran Li wrote [CMRSS](https://github.com/davidk91919/CMRSS).
For their combined test we have to know which Wilcoxon and Stephenson
sums occurred together. We checked the prototype against
[CMRSS's combined p-value](https://github.com/bowers-illinois-edu/CMRSS/blob/5a42ef2db021dc1d673ff1b55831ba9257aaef3c/R/CMRSS_CRE.R).
We also reused [Jake's 100-unit test case in CMRSS](https://github.com/bowers-illinois-edu/CMRSS/blob/5a42ef2db021dc1d673ff1b55831ba9257aaef3c/tests/testthat/test-whole-number-cre.R)
for large scores. The [benchmark](revdoor.md) reports what changed
when each package computed its own p-value from the updated sums.

## Drawing a random sample of assignments

Joseph Wood describes how to [number combinations and recover one by
its position](https://jwood000.github.io/RcppAlgos/articles/CombinatorialSampling.html)
in RcppAlgos. In [fastRI's C++ sampler](../src/assignment_batch.cpp)
we draw a uniform position for blocks of up to 56
units with both arms present. We recover the treated subset ten rows
at a time. Wood also describes [how to request successive combinations](https://jwood000.github.io/RcppAlgos/articles/CombinatoricsIterators.html).
We use independent positions for random draws because a fixed order
can [distort the tail](permutations.md) if we stop early.

For larger blocks with equal treatment groups we use
[fair labels followed by random switches](complete-sampler.md).
For other large blocks we follow the sampling method in R's
`sample.int()` without replacement. After each choice we move the
last available unit into the chosen position. Both methods use
R's `R_unif_index()` to generate uniform integers.

## Comparing whole tests

Jake Bowers, Mark Fredrickson and Ben Hansen wrote
[RItools](https://github.com/markmfredrickson/RItools).
We used the [development version's within-stratum draws](https://github.com/markmfredrickson/RItools/blob/a27b6fe8c0e1f5ec1874804573d5c1b5917733a4/R/sigma_x_test.R#L330-L339)
to check that
we could reproduce the assignments, statistics and p-values in the
[balance test](blocked-speed.md) for the same seed.

Torsten Hothorn and Henric Winell wrote
[libcoin](https://github.com/cran/libcoin/blob/e938c6d6c7d2e40866361895f4d02a57e8ebe5c2/src/libcoin.c).
They group rows by block once and compute linear statistics in C.
After [reading their code](libcoin-source.md) we tried adding the
treated outcomes as we selected units. We timed that change in
[tests of a treated sum](direct-sums.md).

For [several sums on the same draws](combined-sums.md) we used
the functions in Jake Bowers and Myla Burton's riposte that combine
a table of treated sums. We used the same C++ code for the separate
parts of each large Stephenson score in CMRSS. RIQITE carries the
digits before CMRSS compares those sums.

The [survey of other packages](permutation-methods.md) records
comparisons and ideas we have yet to test, including ways to estimate
tail probabilities without visiting every assignment.
