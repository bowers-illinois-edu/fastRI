#' Enumerate treated rank sums under complete randomization
#'
#' Compute one or more treated sums for every subset of `m` units. Use
#' this distribution when all such subsets are equally likely. Supply
#' precomputed scores in unit order. The function does not rank outcomes.
#'
#' @param scores A numeric vector or matrix of finite whole numbers. Each
#'   row represents a unit and each column a score to sum separately.
#' @param m Number of treated units, from zero through the number of units.
#' @param max_entries Positive whole number limiting the total number of
#'   entries in the result. The default allows 8 MB of numeric values.
#'   This limit excludes temporary storage. Increase it explicitly if needed.
#' @return A numeric matrix with one row per assignment and one column per
#'   score, retaining column names. A vector gives a one-column matrix.
#'   Equal sums occur as many times as there are assignments giving them.
#'   The order of assignments is unspecified. Keep scores for a joint test
#'   in the same call so each row refers to a common assignment.
#' @details
#' With `n` units and `k` columns the result has `choose(n, m) * k` entries.
#' The function stops if that exceeds `max_entries` or if the number of
#' rows exceeds R's matrix dimension limit. For large designs, use
#' [sample_rank_sums()] for sums on independent draws or
#' [complete_randomization_batches()] for the assignments themselves.
#'
#' Each score and the sum of the `m` largest absolute scores in each column
#' must be strictly below `2^53` in magnitude. This ensures exact addition
#' even when we update a sum by subtracting one score and adding another.
#' If a caller supplies a large score in several columns, the caller must
#' carry digits before comparing the totals. We never combine columns.
#'
#' Enumeration uses Daniel Steinberg's
#' [revdoor](https://github.com/dstein64/revdoor) implementation of
#' Donald Knuth's Algorithm R. It uses no random numbers.
#' @examples
#' # We treated ranks 1 and 4. Include both pairs whose ranks sum to 5.
#' sums <- exact_rank_sums(1:4, m = 2)
#' mean(sums[, 1] >= 5)  # 4/6
#'
#' # For each assignment, retain the two sums together.
#' ranks <- 1:6
#' scores <- cbind(Wilcoxon = ranks, Stephenson = choose(ranks - 1, 2))
#' joint <- exact_rank_sums(scores, m = 2)
#' observed <- colSums(scores[c(1, 6), ])
#' mean(joint[, "Stephenson"] >= observed["Stephenson"])  # 5/15
#' @export
exact_rank_sums <- function(scores, m, max_entries = 1e6) {
  if (!is.numeric(scores) || is.object(scores) || !length(scores) ||
      (!is.null(dim(scores)) && !is.matrix(scores)) ||
      NROW(scores) > .Machine$integer.max) {
    stop("`scores` must be a nonempty numeric vector or matrix.", call. = FALSE)
  }
  n <- NROW(scores)
  if (!is_count(m) || m > n) {
    stop("`m` must be a whole number of treated units from 0 to n.", call. = FALSE)
  }
  if (!is_count(max_entries) || max_entries < 1) {
    stop("`max_entries` must be a positive whole number.", call. = FALSE)
  }
  count <- choose(n, m)
  if (count > .Machine$integer.max || count * NCOL(scores) > max_entries) {
    stop("Too many rows or entries for exact enumeration. Check choose(n, m) ",
         "and `max_entries`, or use complete_randomization_batches().", call. = FALSE)
  }
  if (!is.matrix(scores)) {
    scores <- matrix(scores, ncol = 1L)
  }
  storage.mode(scores) <- "double"
  check_exact_scores(scores, m)

  # revdoor requires at least two selected units and one unselected unit.
  if (m == 0 || m == n) {
    totals <- if (m == 0) { numeric(ncol(scores)) } else { colSums(scores) }
    result <- matrix(totals, nrow = 1L)
  } else if (m == 1) {
    result <- scores
    rownames(result) <- NULL
  } else {
    result <- .Call(C_exact_rank_sums, scores, as.integer(m), as.integer(count))
  }
  colnames(result) <- colnames(scores)
  result
}

check_exact_scores <- function(scores, m) {
  if (any(!is.finite(scores)) || any(scores != trunc(scores)) ||
      any(abs(scores) >= 2^53)) {
    stop("`scores` must be whole numbers with magnitude below 2^53.", call. = FALSE)
  }
  # Usually the largest single score suffices. When only a few ranks
  # carry large scores, check the largest possible total before refusing.
  if (m * max(abs(scores)) >= 2^53) {
    first <- nrow(scores) - m + 1L
    for (j in seq_len(ncol(scores))) {
      x <- sort.int(abs(scores[, j]), partial = first)
      if (sum(x[first:nrow(scores)]) >= 2^53) {
        stop("A sum of absolute scores can reach 2^53. Supply smaller ",
             "whole-number parts in separate columns.", call. = FALSE)
      }
    }
  }
}
