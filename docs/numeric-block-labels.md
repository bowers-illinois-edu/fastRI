# Numeric block labels

The fastRI samplers group plain numeric block labels by their stored
values because R can print distinct numbers alike.

For example, R stores both `1e15` and `1e15 + 1` exactly.
On the laptop I got one group from the following call.

```r
id <- c(1e15, 1e15 + 1, 1e15, 1e15 + 1)
split(1:4, id)
```

Before the fix both samplers sometimes treated both members of
one pair and neither member of the other. We used consecutive
integer labels in the riposte benchmark, so the fix does not
affect those results.

In the [test](../tests/testthat/test-block-labels.R) I got the same
assignments and sums with these labels as with pairs labeled 1 and 2.

## Using the same strata in the approximations

In the two-pair example below, fastRI returned 0.5 for each
one-sided p-value before the fix. After the fix both equal 1.

We now use `assignment_blocks()` in the linear, joint and
quadratic calculations. We keep distinct numeric labels separate
and drop unused factor levels. Previously we divided zero by zero
when computing the mean for an empty stratum.

The [new tests](../tests/testthat/test-strata-consistency.R)
cover three cases.

- With one treated unit per pair, the treated sum of the scores
  $(0,0)$ in one pair and $(1,1)$ in the other always equals 1.
  Both inclusive one-sided p-values must equal 1.
- We randomize whole schools within districts. We can choose one
  of two schools, one of three and two of three. We keep treatment
  fixed in three other districts. We use all $2 \times 3 \times 3 = 18$
  assignments to check the mean and range of each sum and the
  covariance between sums. We reconstruct each sampler's draws
  independently from the same seed.
- For six pairs we compare each quadratic approximation with itself
  after changing only the pair labels. We choose a statistic above
  its mean because fastRI groups the pairs again when computing
  the saddlepoint upper tail. We also compute that approximation
  from all $2^6 = 64$ assignments to check the second grouping.

Before the fix, 24 of the 73 new expectations failed. After the
fix, all 73 passed. All 715 expectations in the full test suite
passed on the laptop. We did not change the samplers.

On 2026-12-15, devtools::check() on the laptop reported zero
errors, warnings or notes for fastRI 0.0.0.9005. All 715
expectations passed with no skips. R ran the examples and
rebuilt the vignette successfully.
