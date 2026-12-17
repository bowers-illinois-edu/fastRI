# Draw treatment assignments for whole clusters

Supply one row per person. We draw treatment once per cluster and return
each person's assignment in the original row order. For example, when
schools are randomized, all pupils in a school receive the same
treatment. The number of treated pupils can vary across assignments.

## Usage

``` r
cluster_randomization_batches(
  treatment,
  clusters,
  nperm,
  strata = NULL,
  batch_size = max(1, floor(1e+06/length(treatment))),
  storage = "double",
  sampler = "R"
)
```

## Arguments

- treatment:

  Observed zero or one (or logical) per person, constant within each
  cluster.

- clusters:

  Nonmissing cluster identifiers, one per person. Each identifier must
  refer to a single cluster across the entire study.

- nperm:

  Total number of independent assignments to draw.

- strata:

  Optional nonmissing block labels, one per person. Each cluster must be
  in a single block. Omit for complete randomization.

- batch_size:

  Maximum columns per call. The default allows one million
  person-by-assignment entries or at least one column.

- storage:

  Return zeros and ones as `"double"` or `"integer"`.

- sampler:

  Any
  [`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
  sampler. The default is `"R"`. All C++ samplers require R's Rejection
  method.

## Value

A function with the same request and storage rules as
[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md).
Each column gives one assignment with one row per person.

## Details

We draw a uniform subset of the observed number of treated clusters in
each block independently. Without blocks we hold the overall number of
treated clusters fixed. We order clusters by first appearance. With the
same seed and sampler, drawing on just those first rows with
[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
gives the same assignments.

Use
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
with the same `clusters` and C++ sampler to sum individual scores
without creating a label matrix. To weight schools equally using school
means, supply one row per school to the ordinary assignment generator
and compute the statistic separately.

## Examples

``` r
school <- c("A", "B", "A", "C", "D", "C", "C")
z <- c(1, 0, 1, 0, 1, 0, 0)
draw <- cluster_randomization_batches(z, school, 10)
colSums(draw())
#>  [1] 3 4 2 3 2 4 3 3 4 3

# Randomize one school per district.
district <- c(1, 1, 1, 2, 2, 2, 2)
set.seed(781)
draw <- cluster_randomization_batches(z, school, 10, district,
                                      sampler = "cpp_grouped")
Z <- draw()
set.seed(781)
sums <- sample_rank_sums(1:7, z, 10, district, "cpp_grouped", school)
stopifnot(identical(sums, crossprod(Z, 1:7)))
```
