# Exact one-sided randomization test for a treated sum

Compute the probability of a treated sum at least as large as the
observed sum, or at most as large for the lower tail. Both tails include
ties. Scores must stay fixed under reassignment.

## Usage

``` r
exact_linear_tail(
  score,
  treatment,
  strata = NULL,
  lower.tail = FALSE,
  log.p = FALSE,
  max_states = 1e+05,
  max_array_bytes = 2^21
)
```

## Arguments

- score:

  A vector of finite whole numbers, one per randomized unit.

- treatment:

  A binary or logical vector indicating treated units.

- strata:

  A vector of stratum labels in unit order. Use `NULL` for complete
  randomization.

- lower.tail:

  If `TRUE`, count sums less than or equal to the observed sum.
  Otherwise count sums greater than or equal to it.

- log.p:

  If `TRUE`, return the natural logarithm of the probability.

- max_states:

  Maximum number of unresolved combinations of treated count and partial
  sum in each of two tables. Exceeding it stops the test.

- max_array_bytes:

  Byte budget for the two probability arrays together. Use zero to force
  sparse maps. This budget excludes maps and other working memory.

## Value

One numeric probability or its natural logarithm. The probability is
positive because the observed assignment qualifies. If the ordinary
result rounds to zero, the function warns and returns zero. Use
`log.p = TRUE` to retain very small probabilities.

## Details

Each stratum independently assigns treatment uniformly among all subsets
of the observed size. The calculation combines partial sums with the
same treated count and counts all assignments among tied units. It uses
the exact randomization distribution with floating-point probabilities.
It draws no random numbers and stops if it exceeds the state limit.

With one treated person in each of 1,075 independent pairs scored 0 and
1, treating every higher scorer gives an upper tail of `2^(-1075)`. This
lies halfway between zero and the smallest positive double, `2^(-1074)`.
Rounding during the calculation can lead to either result across
platforms. Only a zero result triggers a warning. Use `log.p = TRUE` to
obtain the log probability, `-1075 * log(2)`.

Each absolute score and the sum of the largest `sum(treatment)` absolute
scores must be below `2^53` to keep sum comparisons exact. The bound
applies across all units even when randomization is stratified.

## See also

[`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md),
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)

## Examples

``` r
# Eight of ten pairs have the higher score treated.
y <- rep(1:0, 10)
z <- c(rep(1:0, 8), rep(0:1, 2))
b <- rep(1:10, each = 2)
exact_linear_tail(y, z, b)  # 56/1024 including the 45 ties
#> [1] 0.0546875
exact_linear_tail(y, z, b, lower.tail = TRUE, log.p = TRUE)
#> [1] -0.0108003
```
