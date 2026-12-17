# Is the general sampler ready?

December 16, 2026

We implemented exact one-sided tails at both extremes for fixed scores.
We can use the general sampler now. I would keep the remaining
speed comparisons in [step 2 of the work plan](work-plan.md#2-draw-independent-assignments-faster) open.

We fixed the grouping problem in step 1. In step 2 we added
`cpp_smaller` and `cpp_auto`. Researchers can draw assignments
in batches for their own statistic or compute multiple treated
sums without retaining an assignment matrix. We preserved the
existing defaults and seeded draws. See [the package check and
timings](auto-sampler.md).

For a single treated sum, `cpp_auto` beat libcoin at 48%, 50%
and 52% treated on both machines. At 40% and 60% libcoin beat
`cpp_auto` on both. These timings include more than drawing the
assignments. We then [timed returning labels](storage-and-draws.md) on both
machines. A [private C++ prototype](three-eighths.md) finished
before libcoin at 40% and 60% on both machines. In the
[comparison at 32 allocations](sampler-range.md), we would use
the 3/8 start for a smaller arm of 32% through 43% with 10,000
units. We [tested those cutoffs in 119 blocked designs](sampler-strata.md).
We still need to time a test that uses the labels directly.
We have yet to try numbering subsets in larger strata when only
a few units receive treatment.

## The first exact tails to compute

With two treated units and scores 1, 2, 2, 3, we get six sums.
In sorted order they are 3, 3, 4, 4, 5, 5. Two assignments attain
each extreme. So the inclusive upper tail at 5 and the inclusive
lower tail at 3 both have probability $2/6 = 1/3$.

Before this change, fastRI returned `NaN` and `Inf` for these
p-values on the laptop. Both calls now return 0.3333333.

```r
devtools::load_all()
y <- c(1, 2, 2, 3)
block <- rep(1, 4)
sort(combn(y, 2, sum))
fastperm_spa_linear(y, c(0, 1, 0, 1), block, "greater")$p.value
fastperm_spa_linear(y, c(1, 1, 0, 0), block, "less")$p.value
```

At either extreme fastRI [counts the assignments that tie](tail-theory.md)
in each stratum. The probability of attaining the extreme in every
stratum is the product of the probabilities for independent strata.
We add their logarithms so researchers can recover the log probability
even when R rounds the product to zero.

For the joint normal approximation in step 4, we already compute
the exact design means and covariance in `fastperm_linear_cgf_mv()`.
We still need to compare the approximate joint tails with exact
probabilities, especially near the thresholds researchers use.

## Tests for exact tails

`fastperm_spa_linear()` and `saddlepoint_tail()` still use the
approximation for interior thresholds. With two treated units
and scores 1, 2, 3, 4, the six sums are 3, 4, 5, 5, 6, 7.
At 7 we now get the exact upper-tail p-value of 1/6.
At 5 we still get 0.5 where the exact probability is 4/6.

The [tests](../tests/testthat/test-linear-endpoints.R) include a
design where the two extreme sums have different probabilities.
We treat three of seven units with scores -3, -2, 1, 1, 1, 1, 4.
For the minimum we must take both negative scores and one of
the four 1s. For the maximum we must take the 4 and two of the
four 1s. Of the 35 possible assignments, four attain the minimum
and six attain the maximum.

In a second stratum we treat two of three units with scores
-1, -1, 3. Of three possible assignments, one attains the minimum
and two attain the maximum. We also include a tied pair and fixed
strata. They contribute the same sum on every draw.

Across strata, the lower tail at the minimum is
$(4/35)(1/3) = 4/105$. The upper tail at the maximum is
$(6/35)(2/3) = 12/105$. A researcher using 0.05 as the cutoff
would reject in the first case only.

For decimal scores we check which units received treatment within
each stratum. If they already give the extreme, we keep those units
and sum their scores in input order. R can round the sum of stratum
totals differently. We tested the next numbers R can store beyond
both extremes. The corresponding tail probabilities were zero.

Three reviewers approved the tests. Before the change we saw
29 failures and 13 warnings on the laptop. All 65 new expectations
and all 956 earlier ones now pass without warnings or skips.
For objects saved before this change, rerun `fastperm_linear_cgf()`
to obtain the two log probabilities for `saddlepoint_tail()`.

In [the example with a large fixed score](rounded-extremes.md), fastRI
now returns the exact upper-tail p-value of 1/3. All 11 additional
expectations succeeded on the laptop.

On December 16 we ran `devtools::check()` on fastRI 0.0.0.9006
with R 4.6.2 on the laptop. R reported zero errors, warnings or
notes. All 1,032 expectations succeeded without skips.
