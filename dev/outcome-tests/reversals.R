# One column per independently drawn assignment. Reversals are equally
# likely only under a design invariant to swapping labels by whole group.
reversal_tail <- function(z, block, y, Z, group, kind = c("upper", "quadratic")) {
  kind <- match.arg(kind)
  n <- length(z)
  stopifnot(n > 0, is.null(dim(z)), all(z %in% 0:1),
            is.numeric(y), is.null(dim(y)), length(y) == n, all(is.finite(y)),
            length(block) == n, !anyNA(block), is.null(dim(block)),
            length(group) == n, !anyNA(group), is.null(dim(group)),
            is.matrix(Z), nrow(Z) == n, ncol(Z) > 0, all(Z %in% 0:1))
  blocks <- split(seq_len(n), block, drop = TRUE)
  groups <- split(seq_len(n), group, drop = TRUE)
  for (idx in blocks) {
    half <- length(idx) / 2
    if (length(unique(group[idx])) != 1L || sum(z[idx]) != half ||
        any(colSums(Z[idx, , drop = FALSE]) != half)) {
      stop("Each block must stay in one group and have half treated in every draw.")
    }
  }

  # Score the observed assignment in the same order as the simulated ones.
  # One signed sum per group lets us reuse the outcomes across reversals.
  assignments <- cbind(z, Z)
  totals <- vapply(groups, function(idx) {
    drop(crossprod(y[idx], assignments[idx, , drop = FALSE] - 0.5))
  }, numeric(ncol(assignments)))
  observed <- Reduce(`+`, totals[1, ], init = 0)
  simulated <- totals[-1, , drop = FALSE]
  # Reversing every sign together negates the sum. Compare absolute
  # values for the square to avoid overflow. Keep both signs otherwise.
  quadratic <- kind == "quadratic"
  if (quadratic) {
    observed <- abs(observed)
  }
  hits <- numeric(ncol(Z))
  # Visit sign patterns without storing the full grid of scores.
  visit <- function(j, score) {
    if (j > ncol(simulated)) {
      if (quadratic) {
        score <- abs(score)
      }
      hits <<- hits + (score >= observed)
    } else {
      visit(j + 1L, score + simulated[, j])
      if (!quadratic || j > 1L) {
        visit(j + 1L, score - simulated[, j])
      }
    }
  }
  visit(1L, numeric(ncol(Z)))
  hits / 2^(length(groups) - as.integer(quadratic))
}
