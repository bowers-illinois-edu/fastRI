# Choosing a batch size for exact randomization tests

With
[`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
we can evaluate a statistic on every possible treatment assignment
without keeping all the assignments in memory. We assume complete
randomization or independent randomization within blocks. We hold the
observed number treated fixed and give every subset of that size the
same probability. For whole clusters, we count treated clusters.

## How many assignments should I request at once?

We recommend starting with the default of up to 1,024 assignments per
call. Each assignment takes one column. The default also limits each
matrix to a million entries unless a single column needs more. The
memory and work limits still apply.

Suppose we have ten pairs of schools. We randomly treat one school in
each pair. We have two choices per pair, so we have `2^10 = 1,024`
assignments. With one row per school, all 1,024 fit in one call. With
1,500 pupil rows, 666 columns need 999,000 entries. One more column
would require 1,000,500 entries.

``` r

pair <- rep(1:10, each = 2)
treated <- rep(1:0, 10)
schools <- exact_assignment_batches(treated, strata = pair)
dim(schools())  # 20 schools by 1,024 assignments
#> [1]   20 1024

# Each school has 75 pupils. Pupils in the same school stay together.
school <- rep(1:20, each = 75)
pupils <- exact_assignment_batches(treated[school], strata = pair[school],
                                   clusters = school)
dim(pupils())   # 1,500 pupils by 666 assignments
#> [1] 1500  666
dim(pupils())   # 1,500 pupils by the remaining 358 assignments
#> [1] 1500  358
pupils()        # NULL
#> NULL
```

If the statistic needs large temporary matrices, a smaller `batch_size`
can help. At `batch_size = 100`, the pupil labels in a full batch take
`1,500 * 100 * 8 = 1,200,000` bytes as doubles. With
`storage = "integer"` they take half as much space. Increasing the batch
size can reduce the number of calls. We used 1,024 columns in our
benchmarks. We did not compare batch sizes for speed.

A smaller batch can help meet `max_batch_bytes`, the limit on the bytes
for the returned labels. It cannot reduce the total number of
assignments or labels. If the design exceeds `max_assignments` or
`max_labels`, fastRI stops before returning the function. For a Monte
Carlo test, we can draw independent assignments with functions such as
[`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md).

## What if the last batch is short?

In each of two districts, we independently choose one of two schools
with equal probability. Each entry below represents a pupil. We use the
number of treated pupils as a balance statistic. All four assignments
fit in one default batch. We also try three columns at a time to show
how to handle the shorter final batch.

``` r

school <- c("A", "A", "B", "C", "D", "D")
district <- c(1, 1, 1, 2, 2, 2)
z <- c(0, 0, 1, 0, 1, 1)

upper_tail <- function(width) {
  draw <- exact_assignment_batches(
    z, strata = district, clusters = school, batch_size = width
  )
  hits <- total <- 0
  repeat {
    Z <- draw()
    if (is.null(Z)) { break }
    hits <- hits + sum(colSums(Z) >= sum(z))
    total <- total + ncol(Z)
  }
  hits / total
}
vapply(c(1, 3, 4), upper_tail, numeric(1))
#> [1] 0.75 0.75 0.75
```

We observed three treated pupils. The four assignments give 3, 2, 4 and
3. Two of the first three assignments and the last one give at least
three treated pupils. The upper-tail p-value is
`(2 + 1) / (3 + 1) = 3/4` for every width. At width three, averaging the
two batch proportions would give `(2/3 + 1) / 2 = 5/6`.

For the exact test, use every column once. The observed assignment
already occurs once. The first few columns alone are not a random
sample.
