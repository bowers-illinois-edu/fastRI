# List every treatment assignment in batches

Get each possible assignment once, including the observed assignment.
For each column, compute the statistic for that assignment. Complete
randomization, independent randomization within blocks, and
randomization of whole clusters with or without blocks are supported.

## Usage

``` r
exact_assignment_batches(
  treatment,
  ...,
  strata = NULL,
  clusters = NULL,
  batch_size = min(1024, max(1, floor(1e+06/length(treatment)))),
  storage = "double",
  max_assignments = 1e+05,
  max_labels = 5e+07,
  max_batch_bytes = 64 * 1024^2
)
```

## Arguments

- treatment:

  Observed zeros and ones or logical values, one per input row. With
  clusters, all members must have the same treatment.

- ...:

  Must be empty. Name every argument after `treatment` so that cluster
  identifiers cannot be mistaken for block labels.

- strata:

  Optional block labels, one per input row. Omit for complete
  randomization.

- clusters:

  Optional cluster identifiers, one per input row. Each ID must identify
  one cluster across the study. Each cluster must belong to a single
  block.

- batch_size:

  Maximum columns per call. The default allows up to 1,024 columns and
  targets at most one million matrix entries, with a minimum of one
  column.

- storage:

  Return zeros and ones as `"double"` or `"integer"`.

- max_assignments:

  Maximum number of assignments in the full design.

- max_labels:

  Maximum number of input rows times the total number of assignments,
  including repeated labels for members of a cluster.

- max_batch_bytes:

  Maximum bytes for the entries in one returned matrix. This excludes
  temporary copies and other working memory.

## Value

A function `draw(k = batch_size)`. For a positive whole number `k` up to
`batch_size`, it returns a matrix with the next `k` columns, or all
remaining columns if fewer remain, then `NULL` on subsequent positive
requests. Each row corresponds to an input row in its original position.
Even at the end, `draw(0)` returns a zero-column matrix without
advancing.

## Details

We hold the observed number of treated units fixed within each block.
Without blocks we hold the overall number fixed. With clusters we count
treated clusters, so the number of treated people can vary. We keep all
rows in blocks where everyone or no one received treatment. For block
and cluster labels, use character, numeric, logical or complex vectors
or factors. Convert raw bytes to integers first. Missing labels are an
error. An explicit factor level created by
[`addNA()`](https://rdrr.io/r/base/factor.html) defines a group even
when its label is `NA`.

For an equally weighted exact test, each subset of the required size
must be equally likely within its block, independently across blocks.
Process every column. Do not add the observed assignment again or treat
the first batch as a random sample. No random numbers are used.

Within a block the sets of treated units follow
[`utils::combn()`](https://rdrr.io/r/utils/combn.html) order using input
positions. Clusters are numbered by first appearance. The first varying
block cycles through all its choices before the next block changes.
Creating a new generator with the same inputs restarts the sequence.
Changing the batch size preserves that sequence.

## Choosing a batch size

Start with the default. A smaller `batch_size` reduces the space needed
for a full batch. Each entry takes eight bytes as a double or four as an
integer. A larger batch can reduce the number of calls. Neither change
reduces the total number of assignments or labels. All three limits are
checked before you can request a batch. Exceeding a limit gives an
error. See
[`vignette("exact-assignment-batches", package = "fastRI")`](https://bowers-illinois-edu.github.io/fastRI/articles/exact-assignment-batches.md).

## See also

[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
and
[`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md)
for independent draws,
[`assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
for replaying a supplied matrix.

## Examples

``` r
# Choose one school in each district. The rows represent pupils.
school <- c("A", "A", "B", "C", "D", "D")
district <- c(1, 1, 1, 2, 2, 2)
z <- c(0, 0, 1, 0, 1, 1)
# All four assignments fit by default. Request three to show
# how to include the short final batch in the same upper tail.
draw <- exact_assignment_batches(z, strata = district,
                                 clusters = school, batch_size = 3)
hits <- total <- 0
repeat {
  Z <- draw()
  if (is.null(Z)) { break }
  hits <- hits + sum(colSums(Z) >= sum(z))
  total <- total + ncol(Z)
}
hits / total  # 3/4, including both ties
#> [1] 0.75
```
