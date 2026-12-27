#' fastRI: Fast Randomization Inference
#'
#' Use [perm_test()] for an exact or Monte Carlo test with a function
#' of outcome data and a treatment vector.
#' Use [exact_assignment_batches()] to list every possible assignment
#' under complete or blocked randomization of individuals or whole
#' clusters. For random draws use [complete_randomization_batches()],
#' [blocked_randomization_batches()] or [cluster_randomization_batches()].
#' Use [assignment_batches()] to replay supplied assignments.
#' Use [sample_rank_sums()] to compute several treated sums on each draw.
#' Under complete randomization, [exact_rank_sums()] returns treated
#' sums for every assignment. For linear and quadratic
#' statistics, [fastperm_spa_linear()] and [fastperm_spa_quadratic()]
#' approximate permutation p-values without drawing assignments.
#'
#' @useDynLib fastRI, .registration = TRUE
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
NULL
