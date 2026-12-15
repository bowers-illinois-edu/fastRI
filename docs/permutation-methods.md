# How other R packages draw assignments

For 25 treated per block of 50 we can stop sampling once we know
the 25 treated rows. We need the same 25 rows for all five covariates.
The next opportunity is to add the five covariate values as we select
each row. Then we can subtract the expected treated totals once per
draw. We must sum across blocks before squaring the five differences.

## Sampling and scoring

| Software | What we can learn from the source |
| --- | --- |
| [coin](https://github.com/cran/coin/blob/master/R/MonteCarloDistributions.R) and [libcoin](https://github.com/cran/libcoin/blob/master/src/libcoin.c) | In R_PermutedLinearStatistic the authors group rows by block once. They permute indices and accumulate linear statistics in C. They retain the statistics for each draw. |
| [randomizr](https://github.com/cran/randomizr/blob/master/src/block_assign.cpp) and [ri2](https://github.com/cran/ri2/blob/master/R/conduct_ri_test_function.R) | randomizr assigns labels in compiled code. In the custom statistic path ri2 can use a supplied matrix or generate one, then call the statistic for each column. We can use batches to cap matrix size. |
| [flip](https://rdrr.io/cran/flip/src/R/permSpace.R) | The stratified code stores permutations of row indices. The [scoring code](https://rdrr.io/cran/flip/src/R/utilities.R) can use one permutation for several outcomes. |
| [ritest](https://github.com/grantmcdermott/ritest/blob/main/R/ritest.R) | The authors shuffle labels within strata. They choose between storing draws and generating them on demand based on estimated memory use. |
| [Rfast](https://github.com/cran/Rfast/blob/master/inst/include/Rfast/matrix.hpp) | colShuffle shuffles each column separately. That works for separate draws. Shuffling five covariate columns separately would break their association. |
| [Rfast2](https://github.com/cran/Rfast2/blob/master/src/Random.cpp) | Sample.int removes each selected index by replacing it with the last available one. We use the same idea with R's generator to preserve the seed sequence. |
| [permute](https://github.com/cran/permute/blob/master/R/shuffleSet.R) | For free shuffling within blocks the authors reuse the split indices. With binary treatment we can omit the rest of the shuffle after selecting the treated rows. |
| [RcppAlgos](https://github.com/cran/RcppAlgos/blob/master/src/NthCombination.cpp) | The authors convert a combination's position in an ordered list into the subset directly. For independent draws we must allow repeats across draws. |

## Approximating a tail

In [fastPerm](https://rdrr.io/github/bdsegal/fastPerm/src/R/fastPermFunctions.R)
the authors group assignments by how many units switch groups. They
sample within groups and fit a Poisson regression to estimate unobserved
tail frequencies. For our design we would have to preserve each block's
treated count. I would avoid extrapolating tail probabilities to decide
whether to reject at 0.05 without checking the error in that decision.

In [simctest](https://rdrr.io/cran/simctest/man/simctest.html) the authors
let us supply a function for a single draw. They stop sampling when
the accumulated exceedances cross either of two boundaries. We could
use the same rule within batches. Close to 0.05 we might need many
draws. If we impose a budget we can report an unresolved decision
when neither boundary has been crossed.

## One exact shortcut for binary outcomes

For one binary outcome we can borrow the calculation in
[R's exact Mantel-Haenszel test](https://github.com/wch/r-source/blob/trunk/src/library/stats/src/d2x2xk.c).
Under uniform assignment within independent blocks, the number of
treated successes in a block has a hypergeometric distribution.
For 25 treated it can take at most 26 values. We can combine those
probabilities across blocks by adding the probabilities of ways to
reach the same total. This gives an exact upper tail for total treated
successes without listing assignments. It does not solve the general
five-covariate quadratic test.

When many units share the same covariate values, we can instead
sample treated counts for the distinct rows jointly with
[r2dtable](https://stat.ethz.ch/R-manual/R-devel/RHOME/library/stats/html/r2dtable.html).
We would use the treatment counts and row frequencies within each
block as margins. Separate draws for each covariate would lose their
dependence. We have not timed this alternative.
