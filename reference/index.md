# Package index

## Randomization tests with a user-supplied statistic

- [`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
  : Randomization test with a statistic supplied by the researcher

## Treatment assignments

- [`assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
  [`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
  [`complete_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
  : Draw or replay treatment assignments in batches
- [`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
  : List every treatment assignment in batches
- [`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md)
  : Draw treatment assignments for whole clusters
- [`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md)
  : Enumerate treated rank sums under complete randomization
- [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
  : Sample treated rank sums under complete or blocked randomization

## Exact p-values

- [`exact_linear_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_linear_tail.md)
  : Exact one-sided randomization test for a treated sum

## Saddlepoint p-values

Tail probabilities of a test statistic under the within-stratum
permutation null.

- [`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
  : Permutation p-value for an observed treated sum
- [`fastperm_spa_quadratic()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_quadratic.md)
  : Saddlepoint tail probability of a quadratic form under the
  permutation null
- [`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
  : Saddlepoint tail probability of a linear statistic

## Cumulant generating functions

Exact permutation CGFs of linear statistics, the input to the
saddlepoint.

- [`fastperm_linear_cgf()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_linear_cgf.md)
  : Exact CGF of a linear statistic under the within-stratum permutation
  null
- [`fastperm_linear_cgf_mv()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_linear_cgf_mv.md)
  : Joint CGF of a vector of linear statistics under within-stratum
  permutation
