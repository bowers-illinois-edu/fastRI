# Saddlepoint tail probability of a linear statistic

Computes `P(T >= t)` (default) or `P(T <= t)`. At the minimum and
maximum possible sums, fastRI counts all assignments that attain the
extreme, including ties. Both tails equal one for a constant sum.
Outside the range the probability is zero or one. For thresholds
strictly inside the range, fastRI uses the Lugannani-Rice saddlepoint
approximation with a normal approximation very near the mean. If fastRI
cannot locate the saddlepoint or the Lugannani-Rice calculation gives an
invalid probability, fastRI reports an error. For very small
probabilities use `log.p = TRUE`.

## Usage

``` r
saddlepoint_tail(cgf, t, lower.tail = FALSE, log.p = FALSE)
```

## Arguments

- cgf:

  a `fastperm_cgf` object from
  [`fastperm_linear_cgf()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_linear_cgf.md).

- t:

  the value at which to evaluate the tail.

- lower.tail:

  if `FALSE` (default) return `P(T >= t)`; if `TRUE`, `P(T <= t)`.

- log.p:

  if `TRUE`, return the natural log of the probability.

## Value

a probability in `[0, 1]` (or its log if `log.p = TRUE`).

## Details

If distinct extremes both round to `t`, fastRI reports a precision
error. For a one-sided test at an observed extreme,
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
can identify the extreme using the treatment labels.

## Examples

``` r
cg <- fastperm_linear_cgf(c(1, 2, 3, 4), c(0, 1, 0, 1), rep(1, 4))
saddlepoint_tail(cg, 6)              # P(T >= 6)
#> [1] 0.2448314
```
