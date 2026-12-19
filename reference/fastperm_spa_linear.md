# Saddlepoint permutation p-value for a linear statistic

Computes the within-stratum permutation p-value of the linear statistic
`T = sum_i treatment_i * score_i` with each stratum's treated count
fixed. For one-sided tests at the smallest or largest possible sum,
fastRI computes the exact probability, including ties. For interior
thresholds it uses the approximation in
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md).
If the Lugannani-Rice calculation gives an invalid probability, fastRI
reports an error. In a two-sided test this can happen in either tail,
even when the observed sum is an extreme.

## Usage

``` r
fastperm_spa_linear(
  score,
  treatment,
  strata,
  alternative = c("two.sided", "greater", "less")
)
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

- alternative:

  `"two.sided"` (default), `"greater"` (`P(T >= t_obs)`), or `"less"`
  (`P(T <= t_obs)`).

## Value

a list with `p.value`, the observed `statistic`, the permutation `mean`
and `sd`, the `alternative`, and the underlying `cgf` object.

## Details

For a two-sided test we keep the observed sum and reflect its distance
from the permutation mean into the other tail. When rounding could
change whether the opposite extreme ties, we compare the scores as
stored by R using integer arithmetic. If we cannot distinguish an
interior threshold from an extreme after centering, we report a
precision error.

For a one-sided test, fastRI identifies an observed extreme by comparing
treated and control scores within each stratum. This works even when R
stores the smallest and largest sums as the same number. If an interior
observation rounds to an extreme, fastRI reports a precision error.

## Examples

``` r
score <- c(1, 2, 3, 4)
fastperm_spa_linear(score, c(0, 1, 0, 1), rep(1, 4), alternative = "greater")$p.value
#> [1] 0.2448314
# Two of the six assignments attain the maximum sum of 5.
fastperm_spa_linear(c(1, 2, 2, 3), c(0, 1, 0, 1), rep(1, 4), "greater")$p.value
#> [1] 0.3333333
```
