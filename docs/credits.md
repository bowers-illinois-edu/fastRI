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

## Computing one exact tail

[Mehta, Patel and Senchaudhuri (1992)](assignment-lattice.md)
showed how to group tied scores and discard partial sums that
cannot reach a threshold. In [our C++ calculation](../src/exact_linear_tail.cpp)
we also add the probability of all remaining choices when even
the smallest possible completion reaches the threshold.

We use R's `dhyper` for the probability of treating a given
number of units among those with the same score, conditional
on the number of units we still need to treat in the stratum.
This lets us compute the probability even when R cannot store
the number of assignments. See [the examples and comparison
with enumeration](interior-tails.md).

## Exact tests and draws from tables of counts

We compared [time and peak memory](exact-coin.md) with the
Streitberg and Roehmel shift algorithm in coin. We adopted
[their array layout](codeberg.md) for consecutive sums. In
[fastRI](../src/exact_table.h) we store probabilities in two
arrays so that we can still discard partial choices when all
completions qualify or none do. We [compared these arrays with
our previous method](exact-arrays.md) in the same build.
For tied scores we also want to compare with the libcoin method
that draws tables within strata. We previously timed its method
for individual rows. The [Codeberg source notes](codeberg.md) credit
the authors of coin, libcoin, wilcox, smirnov, inum, free1way and
lehmann and link each idea to the code we read.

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

In [fastRI 0.0.0.9006](auto-sampler.md) we extended our
[fair-label method](complete-sampler.md) to nearby unequal allocations.
We used the [five-unit calculation](near-balance.md#tests-for-the-proposed-change)
to check equal probabilities. The [timings](../dev/smaller-group/range/README.md)
guided our choice between the two methods in `cpp_auto`.

For the [40% and 60% examples](storage-and-draws.md) we considered
a change to our initial labels. We combined three fair bits to mark
each unit with probability 3/8. We adapted [our enumeration for
fair labels](../dev/smaller-group/near-balance/test-unequal.R) to
[count the unequal probabilities of different starts](../dev/storage-and-draws/test-three-bits.R).
We [implemented the 3/8 start](../dev/storage-and-draws/three-eighths/eighths.patch)
in a separate copy of fastRI. We reused our uniform correction method
and [timed both builds against libcoin](three-eighths.md).
For the [32 allocations](sampler-range.md) we reused these methods
and extended [our calculation of expected calls](../dev/smaller-group/near-balance/expected.R)
to [both starting probabilities](../dev/storage-and-draws/range/analysis.R).
We used the same [comparison of cutoff pairs](../dev/storage-and-draws/range/switch.R)
for [smaller strata](sampler-strata.md). We implemented the cutoff rule
in a [private C++ build](../dev/storage-and-draws/strata/strata.patch).
We kept the same cutoffs in `cpp_rule`. We derived the [expected number
of random integer draws](sampler-switching.md) for each method and
compared those predictions with the measured times.

## Drawing controls when most units receive treatment

In [the earlier study without pairs](mixed-strata.md), libcoin took
less time than fastRI. We counted how often we asked R to select
a unit in each stratum. When we treat 90 of 100 units, we can
select ten controls instead. Each possible set of ten controls
leaves exactly one set of 90 treated units. If we draw the controls
uniformly, every treated set has the same probability. This argument
assumes a fixed treated count. It does not establish how to sample
under unequal treatment odds.

Luc Devroye recommended sampling the complement when the sample
exceeds half the population in [Non-Uniform Random Variate Generation,
chapter XII, "Random Sampling" (1986)](https://doi.org/10.1007/978-1-4613-8643-8_12),
[section 2, p. 615](https://www.cs.fsu.edu/~mascagni/Devroye.pdf#page=629).
We found that reference after testing the prototype.

We used the partial shuffle in [R Core Team's R 4.6.2 source](https://svn.r-project.org/R/tags/R-4-6-2/src/main/random.c)
for sampling without replacement. In lines 543--549 R draws a
position uniformly, saves the selected unit and moves the last
available unit into its place. In the [fastRI prototype](../dev/smaller-group/smaller.patch)
we use the rows left at the front of that same array to identify
the treated units. We can return their labels or add their scores
directly. If we subtract the control sum from a rounded total,
we can [lose ties at the observed statistic](assignment-theory.md#reproducibility-and-ties).

For [strata with few treated units](reuse-validation.md) we
adapted this partial shuffle in fastRI. We record each changed
position in the last slot of the list before shortening it.
We [restore those positions](reuse-units.md) before the next
draw. We tested the [C++ implementation](../src/reuse_pool.h)
against R's `sample.int()`.

In each group of 500 units we used a partial shuffle in four
strata. Across those four strata we reduced calls to `R_unif_index()` from $19+10+90+87=206$ to
$19+10+10+36=75$ per assignment. We changed only the last two
strata. We still visit every treated unit to sum its score.

The [timing results](smaller-group-timing.md) compare two builds
that differ only in that shuffle. We timed the full upper-tail test
of one treated sum as well as the assignments and sums separately.
We saw no improvement in studies with pairs alone.
The [benchmark scripts and data](../dev/smaller-group/timing/README.md)
record the designs, seeds, compilers and memory measurements.
The [prototype tests](../dev/smaller-group/test-smaller-group.R)
cover both orders of every possible pair of controls in 57 units.

We then [timed the public option](public-sampler-timing.md) in the
same designs. In the mixed study we compared `cpp_smaller` with
`cpp_pairs` to measure the change from sampling controls while
keeping the pair method fixed. We saved the [scripts and individual
timings](../dev/smaller-group/public/README.md).

## Comparing whole tests

Jake Bowers, Mark Fredrickson and Ben Hansen wrote
[RItools](https://github.com/markmfredrickson/RItools).
We used the [development version's within-stratum draws](https://github.com/markmfredrickson/RItools/blob/a27b6fe8c0e1f5ec1874804573d5c1b5917733a4/R/sigma_x_test.R#L330-L339)
to check that
we could reproduce the assignments, statistics and p-values in the
[balance test](blocked-speed.md) for the same seed.

Torsten Hothorn and Henric Winell wrote
[libcoin 1.0-13](https://github.com/cran/libcoin/blob/e938c6d6c7d2e40866361895f4d02a57e8ebe5c2/src/libcoin.c#L7214-L7264).
They group rows by block once. For each draw they permute within
blocks and compute linear statistics in C.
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

## Choosing a row with equal probability

We compared the [integer sampling code in Rfast and Rfast2](integer-draws.md)
with R's default method. M. E. O'Neill explains why taking a
remainder can favor some rows. Daniel Lemire gives a way to
avoid this bias using multiplication and rejection. Nevin
Brackett-Rozinsky and Daniel Lemire also show how to draw
several row numbers from one random integer. We [timed a private implementation](integer-timing.md)
of the single-row conversion on the laptop and Koelsch.

In the [grouped comparison](grouped-timing.md) we used
Brackett-Rozinsky and Lemire's Algorithm 2 to convert one integer
into multiple positions. We used dynamic programming to choose
the sequence of group sizes with the fewest expected calls to
R's generator. We included the time for this calculation in the
comparison.

## Randomization of whole clusters

We compared fastRI with Alexander Coppock's
[randomizr](https://declaredesign.org/r/randomizr/reference/block_and_cluster_ra.html).
In randomizr 2.0.1 researchers can specify how many schools to
treat in each district with `block_m`. We used this option to
[match the designs](../dev/cluster-comparison/README.md) in the
two packages. We also timed randomizr after reducing the data
to one row per school. In fastRI we record which pupils attend
each school once when we create the generator.
