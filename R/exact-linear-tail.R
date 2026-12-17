# Private comparison with the saddlepoint approximation. Condition on
# the observed treated count in every stratum. The caller supplies one
# fixed score per unit and asks for just one inclusive tail.
.exact_linear_tail <- function(score, treatment, strata = NULL,
                               lower.tail = FALSE, max_states = 100000,
                               max_array_bytes = 2^21, diagnostics = FALSE) {
  n <- length(treatment)
  if (!is.numeric(score) || is.object(score) || !is.null(dim(score)) ||
      length(score) != n || n > .Machine$integer.max) {
    stop("Supply one numeric score per unit.", call. = FALSE)
  }
  if (!is.logical(lower.tail) || length(lower.tail) != 1L || is.na(lower.tail)) {
    stop("`lower.tail` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_count(max_states) || max_states < 1 || max_states > .Machine$integer.max) {
    stop("`max_states` must be a positive whole number up to .Machine$integer.max.",
         call. = FALSE)
  }
  if (!is_count(max_array_bytes) || max_array_bytes > .Machine$integer.max) {
    stop("Supply a nonnegative whole number of bytes up to .Machine$integer.max.",
         call. = FALSE)
  }
  if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics)) {
    stop("`diagnostics` must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(strata)) {
    strata <- rep.int(1L, n)
  }
  blocks <- assignment_blocks(treatment, strata)
  score <- as.double(score)
  check_exact_scores(matrix(score, ncol = 1L), sum(treatment))

  # Sign reversal includes the ties in the lower tail. Subtracting
  # the inclusive upper tail from one would drop those assignments.
  if (lower.tail) {
    score <- -score
  }
  observed <- sum(score[as.logical(treatment)])
  counts <- vapply(blocks, function(i) { as.integer(sum(treatment[i])) }, integer(1))
  if (length(blocks) > 1L) {
    score <- score[unlist(blocks, use.names = FALSE)]
  }
  result <- .Call(C_exact_linear_tail, score, lengths(blocks, use.names = FALSE),
                  counts, observed, as.integer(max_states),
                  as.integer(max_array_bytes), diagnostics)
  if (!diagnostics) {
    return(result)
  }
  bytes <- result[2L]
  storage <- if (bytes < 0) { "none" } else if (bytes == 0) { "map" } else { "array" }
  list(p.value = result[1L], storage = storage, array_bytes = max(0, bytes))
}
