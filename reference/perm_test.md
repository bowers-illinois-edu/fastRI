# Randomization test with a statistic supplied by the researcher

Test the sharp null of no treatment effect on any unit. Supply a
function of the outcome data and one assignment. fastRI can list all
assignments or draw independently from the design.

## Usage

``` r
perm_test(
  outcome,
  treatment,
  ...,
  statistic,
  method,
  alternative,
  strata = NULL,
  clusters = NULL,
  nperm = NULL,
  center = NULL,
  batch_size = NULL
)
```

## Arguments

- outcome:

  A vector, matrix or data frame. Supply one entry or row per treatment
  label in the same order. A data frame can include covariates. fastRI
  passes this object unchanged to `statistic`.

- treatment:

  Observed zeros and ones or logical values.

- ...:

  Must be empty. Name all arguments after `treatment` in full.

- statistic:

  A function called as `statistic(outcome, z)` where `z` is an unnamed
  numeric vector of zeros and ones in input order. It must return one
  finite number using the same rule for every assignment. Use the
  supplied labels, including for any model refit. Do not draw random
  numbers or depend on results from earlier calls.

- method:

  Required. Use `"exact"` to enumerate or `"monte_carlo"` to sample with
  replacement. The method never changes automatically.

- alternative:

  Required. Use `"greater"` for values at least as large as observed,
  `"less"` for values at most as large or `"two.sided"` for absolute
  distances from `center` at least as large as the observed distance.

- strata:

  Optional block labels, one per input row. Omit for complete
  randomization.

- clusters:

  Optional cluster identifiers, one per input row. Each ID must identify
  one cluster across the study. All members must share one treatment and
  one block.

- nperm:

  For Monte Carlo, a positive whole number of independent draws chosen
  in advance, excluding the observation. Omit for exact tests.

- center:

  For two-sided tests, a finite reference value chosen independently of
  the observed assignment. Omit for one-sided tests.

- batch_size:

  Maximum number of assignments to generate at once. The default allows
  up to 1,024 columns and targets at most one million entries with a
  minimum of one column. Reduce it to save memory. The statistic
  receives one assignment per call either way.

## Value

A list with the observed `statistic`, `p.value`, the number strictly
more extreme (`more.extreme`), `ties` and `total`. The observation
contributes one tie. The p-value is `(more.extreme + ties) / total`. The
list also contains `method`, `alternative`, `center`, the batch size
limit `batch_size`, `nperm` and `sampler`. The last two are `NULL` under
enumeration.

## Details

Each subset of the observed treated count must be equally likely within
each block, independently across blocks. Without blocks the same
condition applies to the whole experiment. When schools are randomized,
fastRI holds the number of treated schools fixed and repeats each
school's label for its pupils. The number of treated pupils can change.
The researcher chooses how to weight observations.

The test stops if a block has no treatment variation. Check the design
and the rows supplied to the test. A failed fit or invalid result stops
the test and identifies the observation or reassignment. fastRI cannot
verify that the statistic uses only the supplied assignment or that it
is defined for every possible assignment.

Enumeration includes the observed assignment once. The limits from
[`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
apply (100,000 assignments, 50 million labels overall and 64 MiB of
entries per returned matrix). Monte Carlo uses the `"cpp_rule"` sampler
and requires R's `sample.kind = "Rejection"`. Set the seed before
calling the test to reproduce draws with the same data order and random
number settings. With Monte Carlo the observation counts once in
addition to all draws, including any repeats of that assignment.

The test compares the statistic and center as ordinary R doubles. Use
ordinary integer or double results. Conversion from other numeric
classes can lose precision. The test includes exact ties. Rounding can
separate mathematical ties. Exact refers to enumerating all assignments.
The test does not correct arithmetic in `statistic`.

## See also

[`complete_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md),
[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md),
[`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md)
for callers that need the assignments.

## Examples

``` r
# Of four equally likely treated outcomes, 1 and 7 are both
# three units away from their null mean of 4. The p-value is 2/4.
y <- c(1, 3, 5, 7)
z <- c(0, 0, 0, 1)
treated <- function(y, z) { y[z == 1] }
perm_test(y, z, statistic = treated, method = "exact",
          alternative = "two.sided", center = mean(y))$p.value
#> [1] 0.5

# One school per district. Compute the variance among pupils.
school <- c("A", "B", "C", "D", "B", "C", "D", "D")
district <- ifelse(school %in% c("A", "B"), 1, 2)
y <- c(0, 0, -1, 3, 2, 5, 4, 5)
z <- school %in% c("A", "D")
difference <- function(y, z) {
  stats::var(y[z == 1]) - stats::var(y[z == 0])
}
set.seed(731)
perm_test(y, z, statistic = difference, strata = district,
          clusters = school, method = "monte_carlo", nperm = 999,
          alternative = "greater")$p.value
#> [1] 0.751
```
