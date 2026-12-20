# Exact CGF of a linear statistic under the within-stratum permutation null

Builds the cumulant generating function of the linear statistic
`T = sum_i treatment_i * score_i` referred to the permutation null that
holds each stratum's treated count fixed (a simple random sample of
treated units within each stratum). The returned object carries the
exact permutation mean, variance, and support of `T`, plus closures for
`K(theta)` and its first two derivatives, which
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
inverts into a tail probability.

## Usage

``` r
fastperm_linear_cgf(score, treatment, strata)
```

## Arguments

- score:

  numeric vector of per-unit scores `c_i` (for a centred representation,
  the within-stratum-centred values).

- treatment:

  0/1 vector; its per-stratum sums give the treated counts that define
  the permutation null.

- strata:

  factor or vector of stratum labels, the same length as `score`.

## Value

an object of class `fastperm_cgf`: a list with `cgf`, `d1`, `d2`
(closures in `theta`), and the scalars `mean`, `variance`, `supmin`,
`supmax`, `log_p_min` and `log_p_max`. The last two give the natural
logs of the probabilities of attaining the minimum and maximum. We count
all choices tied at each cutoff using the supplied scores. Two logical
values, `observed_min` and `observed_max`, indicate whether the observed
assignment attains each extreme. Both are true if the treated sum is
constant over all assignments.

## Details

The variance can exceed the range of R numbers or round to zero even
when R can store the standard deviation. Use the `sd` returned by
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
in this case.

We compute the derivatives as the mean and variance of the treated sum
when we weight each assignment by `exp(theta * T)`. We report both
derivatives in the original score units.

## Examples

``` r
score <- c(1, 2, 3, 4)
cg <- fastperm_linear_cgf(score, c(0, 1, 0, 1), rep(1, 4))
cg$mean
#> [1] 5
```
