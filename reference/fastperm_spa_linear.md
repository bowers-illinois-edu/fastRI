# Permutation p-value for an observed treated sum

We hold the number treated fixed within each stratum and compute a
p-value for `T = sum(treatment * score)`. Both one-sided and two-sided
tests include ties. For a two-sided test we compare absolute distances
from the permutation mean.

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

If treatment varies in just one stratum and that stratum has one treated
unit or one control, fastRI computes the exact p-value for all three
alternatives. Each unit in that stratum has the same chance of being the
only treated unit or the only control. The other strata contribute the
same amount to every treated sum.

In other designs fastRI computes exact one-sided probabilities at the
smallest and largest possible sums. For interior thresholds fastRI uses
the approximation in
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md).
If fastRI cannot locate the saddlepoint or the Lugannani-Rice
calculation gives an invalid probability, fastRI reports an error. In a
two-sided test this can happen in either tail, even when the observed
sum is an extreme.

For a two-sided test we keep the observed sum and reflect its distance
from the permutation mean into the other tail. When rounding could
change whether the opposite extreme ties, we compare the scores as
stored by R using integer arithmetic. When approximating a tail, if we
cannot distinguish an interior threshold from an extreme after
centering, we report a precision error.

For a one-sided test, fastRI identifies an observed extreme by comparing
treated and control scores within each stratum. This works even when R
stores the smallest and largest sums as the same number. If we need an
approximation but the observation rounds to an extreme, fastRI reports a
precision error.

We compute the standard deviation in scaled units before restoring the
original units. This lets us report a finite, positive standard
deviation even when the variance overflows or rounds to zero.

## Examples

``` r
# With one treated unit, two of the three possible scores are at least 0.
fastperm_spa_linear(c(-1, 0, 1), c(0, 1, 0), rep(1, 3), "greater")$p.value
#> [1] 0.6666667
score <- c(1, 2, 3, 4)
fastperm_spa_linear(score, c(0, 1, 0, 1), rep(1, 4), alternative = "greater")$p.value
#> [1] 0.2448314
# Two of the six assignments attain the maximum sum of 5.
fastperm_spa_linear(c(1, 2, 2, 3), c(0, 1, 0, 1), rep(1, 4), "greater")$p.value
#> [1] 0.3333333
```
