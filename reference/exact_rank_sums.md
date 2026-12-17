# Enumerate treated rank sums under complete randomization

Compute one or more treated sums for every subset of `m` units. Use this
distribution when all such subsets are equally likely. Supply
precomputed scores in unit order. The function does not rank outcomes.

## Usage

``` r
exact_rank_sums(scores, m, max_entries = 1e+06)
```

## Arguments

- scores:

  A numeric vector or matrix of finite whole numbers. Each row
  represents a unit and each column a score to sum separately.

- m:

  Number of treated units, from zero through the number of units.

- max_entries:

  Positive whole number limiting the total number of entries in the
  result. The default allows 8 MB of numeric values. This limit excludes
  temporary storage. Increase it explicitly if needed.

## Value

A numeric matrix with one row per assignment and one column per score,
retaining column names. A vector gives a one-column matrix. Equal sums
occur as many times as there are assignments giving them. The order of
assignments is unspecified. Keep scores for a joint test in the same
call so each row refers to a common assignment.

## Details

With `n` units and `k` columns the result has `choose(n, m) * k`
entries. The function stops if that exceeds `max_entries` or if the
number of rows exceeds R's matrix dimension limit. For large designs,
use
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
for sums on independent draws or
[`complete_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
for the assignments themselves.

Each score and the sum of the `m` largest absolute scores in each column
must be strictly below `2^53` in magnitude. This ensures exact addition
even when we update a sum by subtracting one score and adding another.
If a caller supplies a large score in several columns, the caller must
carry digits before comparing the totals. We never combine columns.

Enumeration uses Daniel Steinberg's
[revdoor](https://github.com/dstein64/revdoor) implementation of Donald
Knuth's Algorithm R. It uses no random numbers.

## Examples

``` r
# We treated ranks 1 and 4. Include both pairs whose ranks sum to 5.
sums <- exact_rank_sums(1:4, m = 2)
mean(sums[, 1] >= 5)  # 4/6
#> [1] 0.6666667

# For each assignment, retain the two sums together.
ranks <- 1:6
scores <- cbind(Wilcoxon = ranks, Stephenson = choose(ranks - 1, 2))
joint <- exact_rank_sums(scores, m = 2)
observed <- colSums(scores[c(1, 6), ])
mean(joint[, "Stephenson"] >= observed["Stephenson"])  # 5/15
#> [1] 0.3333333
```
