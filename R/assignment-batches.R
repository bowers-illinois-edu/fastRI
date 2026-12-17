is_count <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x == floor(x)
}

check_batch_size <- function(batch_size) {
  if (!is_count(batch_size) || batch_size < 1) {
    stop("`batch_size` must be a positive whole number.", call. = FALSE)
  }
}

check_request <- function(k, batch_size) {
  if (!is_count(k) || k > batch_size) {
    stop("`k` must be a whole number from 0 to batch_size.", call. = FALSE)
  }
}

check_storage <- function(storage) {
  if (!is.character(storage) || length(storage) != 1L ||
      !storage %in% c("double", "integer")) {
    stop("`storage` must be \"double\" or \"integer\".", call. = FALSE)
  }
}

#' Draw or replay treatment assignments in batches
#'
#' Use these functions to evaluate a statistic of your choice on the same
#' assignments across tests or to process a few assignments at a time.
#' Each row represents a randomized unit. Each column is one assignment.
#'
#' @details
#' With complete randomization each subset of `m` units has equal probability.
#' With blocked randomization we draw independently across blocks.
#' We hold each block's observed treated count fixed. Use this design when
#' subsets of that size are equally likely within each block.
#' Blocks with everyone or no one treated use no random numbers.
#' The same holds for complete randomization with `m = n` or `m = 0`.
#'
#' Both generators sample independently across columns. They neither add
#' the observed assignment nor exclude it. With the same seed and sampler,
#' changing storage or splitting requests preserves the draws in order
#' if you make no other random draws between requests.
#' Changing the sampler can give different draws for the same seed.
#'
#' With `sampler = "cpp"`, blocks of up to 56 units use one uniform
#' choice among numbered subsets. In larger blocks with half treated,
#' we draw independent fair labels and switch uniformly selected units
#' from the larger group until the two groups have equal size. In other
#' large blocks we select treated units without replacement. Complete
#' randomization uses the same rules with a single block.
#'
#' For blocked randomization, `sampler = "cpp_pairs"` first draws treatment
#' for pairs with one treated member, in block order. Each bit of a
#' uniform 30-bit integer selects one member of a different pair. The
#' sampler discards unused bits at the end of each assignment. It uses
#' the `"cpp"` method for the other blocks, in their original block order.
#' Without such pairs, `"cpp_pairs"` and `"cpp"` give identical draws.
#'
#' With `sampler = "cpp_smaller"`, both generators use the pair method
#' above, even for a single pair. In blocks larger than 56 with more
#' treated units than controls, we draw the controls without replacement.
#' Each possible control set leaves exactly one treated set. For example,
#' with 90 of 100 treated we need only ten random selections. We use
#' the `"cpp"` method for all other blocks.
#'
#' With `sampler = "cpp_grouped"` we use the same designs as
#' `"cpp_smaller"`. In blocks larger than 56 with unequal arm sizes,
#' we can choose several units from one 30-bit integer. We plan groups
#' once per batch to minimize the expected calls to R's random number
#' generator. We retry a whole group when needed to give all ordered
#' choices equal probability. The original sampler remains available
#' for reproducing earlier draws.
#'
#' For whole clusters, use [cluster_randomization_batches()] with or
#' without strata.
#'
#' With `sampler = "cpp_auto"` we choose separately for each block.
#' In blocks larger than 56 with 45% through 55% treated, inclusive,
#' we start with independent fair labels. If we have too many treated
#' units we switch uniformly chosen treated units to control. If we have
#' too few we switch uniformly chosen controls to treatment. We stop at
#' the requested count. In other blocks we use the `"cpp_smaller"` method.
#' We chose these cutoffs for speed. All methods give each permissible
#' assignment the same probability.
#'
#' With `sampler = "cpp_rule"` we keep the `"cpp_smaller"` method for
#' blocks of up to 56 units. In larger blocks we use the fraction in
#' the smaller group (treated or control). Below 32% we select that
#' group without replacement. From 32% through 43%, inclusive, we mark
#' each unit independently with probability 3/8 for the smaller group.
#' Above 43% we start with independent fair labels. In either case
#' with initial labels we switch uniformly chosen members of the group
#' with too many units until we reach the required counts. We choose
#' the method from the design alone, so the choice does not depend on
#' the outcomes or the computer.
#'
#' Use the same C++ sampler in [sample_rank_sums()] to compute treated
#' sums on the same draws.
#'
#' Use `assignment_batches()` to replay supplied columns in order with their
#' original storage, labels and repetitions. Replay uses no random numbers.
#' The caller computes the statistic and p-value.
#'
#' @param assignments A matrix with one assignment per column.
#' @param batch_size Maximum number of columns per call. For new draws the
#'   default allows one million matrix entries or at least one column.
#' @param n Number of units.
#' @param m Number of treated units.
#' @param nperm Total number of assignments to draw.
#' @param storage Return zeros and ones as `"double"` (default) or `"integer"`.
#' @param sampler Both generators accept `"R"` (default), `"cpp"`,
#'   `"cpp_smaller"`, `"cpp_grouped"`, `"cpp_auto"` and `"cpp_rule"`.
#'   [blocked_randomization_batches()] also accepts `"cpp_pairs"`.
#'   All C++ samplers require R's default
#'   `RNGkind(sample.kind = "Rejection")` for random draws.
#' @param treatment Vector of observed treatment indicators (zero or one).
#' @param strata One nonmissing block label per unit.
#' @return A function `draw(k = batch_size)`. For a positive whole number
#'   `k` up to `batch_size`, it returns a matrix with the next `k` columns
#'   or all remaining columns if fewer remain. It returns `NULL` when none
#'   remain. Even then, `draw(0)` returns a zero-column matrix without
#'   advancing the position or using random numbers.
#' @examples
#' set.seed(701)
#' draw <- complete_randomization_batches(6, 3, nperm = 5, batch_size = 3)
#' draw(2)
#' draw()
#'
#' # Draw ten controls per assignment. Return one label per unit.
#' draw <- complete_randomization_batches(100, 90, 5, sampler = "cpp_smaller")
#' colSums(draw())
#'
#' # Draw 49 treated units out of 100 on each assignment.
#' draw <- complete_randomization_batches(100, 49, 5, sampler = "cpp_auto")
#' colSums(draw())
#'
#' # Mark controls first because they make up 40% of the block.
#' draw <- complete_randomization_batches(100, 60, 5, sampler = "cpp_rule")
#' colSums(draw())
#'
#' # Independent treatment assignments in two matched pairs.
#' paired <- blocked_randomization_batches(c(1, 0, 1, 0), c(1, 1, 2, 2),
#'                                         nperm = 4, sampler = "cpp")
#' paired()
#'
#' # One treated in a pair and two treated in a triple.
#' z <- c(1, 0, 1, 0, 1)
#' block <- c(1, 1, 2, 2, 2)
#' set.seed(702)
#' draw <- blocked_randomization_batches(z, block, 10, sampler = "cpp_pairs")
#' Z <- draw()
#' set.seed(702)
#' sums <- sample_rank_sums(1:5, z, 10, block, sampler = "cpp_pairs")
#' stopifnot(identical(sums, crossprod(Z, 1:5)))
#'
#' z <- c(1, 0, 0, 1)
#' draw <- blocked_randomization_batches(z, c(1, 1, 2, 2), 10, storage = "integer")
#' Z <- draw()
#' replay <- assignment_batches(Z, batch_size = 4)
#' crossprod(c(3, 1, 2, 4), replay())
#' @export
assignment_batches <- function(assignments, batch_size) {
  if (!is.matrix(assignments)) {
    stop("`assignments` must be a matrix with one column per assignment.",
         call. = FALSE)
  }
  check_batch_size(batch_size)

  # Each caller has its own position. Keep only that position between
  # calls in addition to the supplied matrix and the size of a batch.
  total <- ncol(assignments)
  done <- 0
  function(k = batch_size) {
    check_request(k, batch_size)
    if (k == 0) {
      return(assignments[, integer(0), drop = FALSE])
    }
    if (done == total) {
      return(NULL)
    }
    last <- min(done + k, total)
    # The scoring functions expect a matrix even for a single assignment.
    batch <- assignments[, seq.int(done + 1, last), drop = FALSE]
    done <<- last
    batch
  }
}
