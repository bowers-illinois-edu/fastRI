#' Sample treated rank sums under complete or blocked randomization
#'
#' Supply precomputed scores for each unit. The C++ sampler adds the
#' treated scores as it draws each assignment. It uses the same assignment
#' for every score column without storing a matrix of assignments.
#'
#' @param scores A plain numeric vector or matrix of finite whole numbers.
#'   Each row represents a unit in the same order as `treatment`. Each
#'   column gives the scores for one sum. The caller computes the ranks.
#' @param treatment A vector of zeros and ones or logical values.
#'   One or `TRUE` indicates a treated unit.
#' @param nperm Number of independent assignments to draw. Supply a
#'   nonnegative whole number no larger than `.Machine$integer.max`.
#' @param strata Optional vector of nonmissing block labels, one per unit.
#'   The default `NULL` specifies complete randomization.
#' @param clusters Optional cluster identifiers, one per person. When
#'   supplied, we draw treatment for whole clusters and sum the individual
#'   scores of all treated people. See [cluster_randomization_batches()].
#' @param sampler Use `"cpp"` (default) for the original C++ draws,
#'   `"cpp_pairs"` to draw up to 30 matched pairs per random integer or
#'   `"cpp_smaller"` to also draw controls in large strata with a
#'   treated majority. Use `"cpp_auto"` or `"cpp_rule"` to choose a method separately
#'   for each stratum according to its size and treated fraction.
#'   Use `"cpp_grouped"` to draw several positions from one random integer
#'   when this reduces the expected number of calls to R's generator.
#' @return A numeric matrix with `nperm` rows and one column per score,
#'   retaining the column names. A vector gives one column. Each row
#'   contains the treated sums for one draw, including any repeats.
#' @details
#' Under complete randomization the sampler draws a uniform subset of
#' the observed number of treated units. With `strata` it draws independently
#' within each block, holding the observed treated count fixed there.
#' With `clusters`, the counts refer to treated clusters. Each cluster
#' must have a single treatment and block label. We add scores within
#' clusters before drawing and preserve the original score weights.
#' The sampler never inserts the observed assignment. It keeps that
#' assignment each time it occurs by chance. The caller computes p-values.
#'
#' With the same seed, design and C++ sampler, the result agrees with
#' `crossprod(Z, scores)` for assignment columns `Z` drawn with
#' [blocked_randomization_batches()]. For a single stratum, `"cpp"`,
#' `"cpp_smaller"`, `"cpp_auto"` and `"cpp_rule"` agree with
#' [complete_randomization_batches()] using the same sampler.
#' Changing the sampler can change the draws.
#' Use R's default `sample.kind = "Rejection"`.
#'
#' With `"cpp_pairs"` and `"cpp_smaller"` we draw all pairs with one
#' treated member first. In strata larger than 56 with more treated units
#' than controls, `"cpp_smaller"` draws the controls without replacement.
#' We add the remaining treated scores directly because subtracting
#' control scores from a rounded total can change ties. For other strata
#' we use the original C++ method.
#'
#' With `"cpp_grouped"` we use the rule in [assignment_batches()] to
#' group positions in the partial shuffle. The draws can differ from
#' those with `"cpp_smaller"` at the same seed.
#'
#' For rank sums with `"cpp_smaller"` or `"cpp_grouped"` we reuse unit lists
#' in strata of at least 2,048 units with at most 2.5% treated. After
#' each draw we restore the positions we changed. This saves work
#' when few units receive treatment and preserves the seeded draws.
#'
#' With `"cpp_auto"` we use the `"cpp_smaller"` method except
#' in strata larger than 56 with 45% through 55% treated, inclusive.
#' There we draw independent fair labels and switch uniformly chosen
#' units until we reach the observed treated count. See
#' [assignment_batches()] for the rule. The draws can differ for later
#' strata too because the methods consume different random numbers.
#'
#' With `"cpp_rule"` we also keep the pair and small-stratum methods.
#' In strata larger than 56 we select the smaller group directly below
#' 32%, start with probability 3/8 from 32% through 43% inclusive and
#' start with probability 1/2 above 43%. We correct the initial labels
#' to preserve the treated count as described in [assignment_batches()].
#' Even when we mark controls we sum the treated scores directly.
#'
#' To limit memory, split the draws across calls. Their order stays the
#' same if you make no other random draws between calls.
#'
#' For tied midranks, multiplying all ranks by two gives whole numbers
#' and preserves the ordering of their sums. As in [exact_rank_sums()],
#' each absolute score must be below `2^53`. Without clusters, for `m` treated units the
#' sum of the `m` largest absolute scores in each column must also be
#' below `2^53`. This check can reject a safe sum when the design prevents
#' treating those units together. With clusters, we check the largest
#' attainable sum of absolute scores given the treated cluster counts
#' within each block. If you represent large scores by digits
#' in separate columns, supply a plain matrix and carry digits yourself
#' before comparing sums.
#' @examples
#' # Treat two of four. Both ways to treat a tied low rank with the
#' # highest rank count in the upper tail. Add the observation once.
#' z <- c(1, 0, 0, 1)
#' scores <- 2 * rank(c(1, 1, 2, 3))
#' observed <- sum(scores[z == 1])
#' set.seed(901)
#' sums <- sample_rank_sums(scores, z, nperm = 10000)
#' (1 + sum(sums[, 1] >= observed)) / (1 + nrow(sums))
#'
#' # Compare sums with the labels from the same draws.
#' z <- as.numeric(1:100 <= 90)
#' set.seed(902)
#' draw <- complete_randomization_batches(100, 90, 10, sampler = "cpp_smaller")
#' Z <- draw()
#' set.seed(902)
#' sums <- sample_rank_sums(1:100, z, 10, sampler = "cpp_smaller")
#' stopifnot(identical(sums, crossprod(Z, 1:100)))
#'
#' # Treat one of three in block a and two of three in block b.
#' # A rank sum of seven can include one or two treated top ranks.
#' block <- rep(c("a", "b"), 3)
#' z <- c(0, 1, 1, 0, 0, 1)
#' r <- rep(1:3, each = 2)
#' scores <- cbind(rank = r, top = as.numeric(r == 3))
#' joint <- sample_rank_sums(scores, z, nperm = 10000, strata = block)
#' table(joint[, "rank"], joint[, "top"])
#' @export
sample_rank_sums <- function(scores, treatment, nperm, strata = NULL,
                             sampler = "cpp", clusters = NULL) {
  check_sampler(sampler, c("cpp", "cpp_pairs", "cpp_smaller", "cpp_auto",
                           "cpp_rule", "cpp_grouped"))
  n <- length(treatment)
  if (!is_count(nperm) || nperm > .Machine$integer.max) {
    stop("`nperm` must be a nonnegative whole number of matrix rows.", call. = FALSE)
  }
  if (!is.numeric(scores) || is.object(scores) || !length(scores) ||
      (!is.null(dim(scores)) && !is.matrix(scores)) ||
      NROW(scores) != n || n > .Machine$integer.max) {
    stop("Supply a numeric score vector or matrix with one row per unit.",
         call. = FALSE)
  }
  if (!is.null(clusters)) {
    design <- cluster_design(treatment, clusters, strata)
    treatment <- design$treatment
    strata <- design$strata
  } else if (is.null(strata)) {
    strata <- rep.int(1L, n)
  }
  blocks <- assignment_blocks(treatment, strata)
  widths <- lengths(blocks, use.names = FALSE)
  counts <- vapply(blocks, function(i) { sum(treatment[i]) }, numeric(1))
  scores <- as.matrix(scores)
  storage.mode(scores) <- "double"
  if (is.null(clusters)) {
    check_exact_scores(scores, sum(counts))
  } else {
    scores <- cluster_totals(scores, design$id, blocks, counts)
  }
  if (nperm == 0) {
    empty <- matrix(numeric(), 0, ncol(scores))
    colnames(empty) <- colnames(scores)
    return(empty)
  }
  check_sampling_method(any(counts > 0 & counts < widths))

  # Put each unit's scores together in sampling order once. This avoids
  # looking up the unit's original row for each of the nperm draws.
  rows <- if (length(blocks) == 1L) { NULL } else { unlist(blocks, use.names = FALSE) }
  ordered <- if (is.null(rows)) { scores } else { scores[rows, , drop = FALSE] }
  sums <- compiled_draw(sampler, rows, widths, as.integer(counts),
                        as.integer(nperm), FALSE, t(ordered))
  colnames(sums) <- colnames(scores)
  sums
}
