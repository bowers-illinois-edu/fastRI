# fastRI: Fast Randomization Inference

Use
[`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
for an exact or Monte Carlo test with a function of outcome data and a
treatment vector. Use
[`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
to list every possible assignment under complete or blocked
randomization of individuals or whole clusters. For random draws use
[`complete_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md),
[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
or
[`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md).
Use
[`assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
to replay supplied assignments. Use
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
to compute several treated sums on each draw. Under complete
randomization,
[`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md)
returns treated sums for every assignment. For linear and quadratic
statistics,
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
and
[`fastperm_spa_quadratic()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_quadratic.md)
approximate permutation p-values without drawing assignments.

## See also

Useful links:

- <https://bowers-illinois-edu.github.io/fastRI/>

- <https://github.com/bowers-illinois-edu/fastRI>

- Report bugs at <https://github.com/bowers-illinois-edu/fastRI/issues>

## Author

**Maintainer**: Jake Bowers <jake@jakebowers.org>

Authors:

- Jake Bowers <jake@jakebowers.org>

Other contributors:

- Daniel Steinberg (Author of the included revdoor.hpp library)
  \[contributor, copyright holder\]
