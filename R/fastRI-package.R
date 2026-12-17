#' fastRI: Fast Randomization Inference
#'
#' Draw or replay treatment assignments in batches under complete or
#' blocked randomization. Use [cluster_randomization_batches()] for
#' whole clusters. Use [sample_rank_sums()] to compute several
#' treated sums on each draw or [exact_rank_sums()] to enumerate all
#' assignments under complete randomization. For linear and quadratic
#' statistics, [fastperm_spa_linear()] and [fastperm_spa_quadratic()]
#' approximate permutation p-values without drawing assignments.
#'
#' @useDynLib fastRI, .registration = TRUE
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
NULL
