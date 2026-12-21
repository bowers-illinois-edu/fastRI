#' Exact one-sided randomization test for a treated sum
#'
#' Compute the probability of a treated sum at least as large as the
#' observed sum, or at most as large for the lower tail. Both tails
#' include ties. Scores must stay fixed under reassignment.
#'
#' @param score A vector of finite whole numbers, one per randomized unit.
#' @param treatment A binary or logical vector indicating treated units.
#' @param strata A vector of stratum labels in unit order. Use `NULL` for
#'   complete randomization.
#' @param lower.tail If `TRUE`, count sums less than or equal to the
#'   observed sum. Otherwise count sums greater than or equal to it.
#' @param log.p If `TRUE`, return the natural logarithm of the probability.
#' @param max_states Maximum number of unresolved combinations of treated
#'   count and partial sum in each of two tables. Exceeding it stops the test.
#' @param max_array_bytes Byte budget for the two probability arrays together.
#'   Use zero to force sparse maps. This budget excludes maps and other
#'   working memory.
#' @return One numeric probability or its natural logarithm. The probability
#'   is positive because the observed assignment qualifies. If the ordinary
#'   result rounds to zero, the function warns and returns zero. Use
#'   `log.p = TRUE` to retain very small probabilities.
#' @details
#' Each stratum independently assigns treatment uniformly among all subsets
#' of the observed size. The calculation combines partial sums with the same
#' treated count and counts all assignments among tied units. It uses the
#' exact randomization distribution with floating-point probabilities.
#' It draws no random numbers and stops if it exceeds the state limit.
#'
#' With one treated person in each of 1,075 independent pairs scored
#' 0 and 1, treating every higher scorer gives an upper tail of
#' `2^(-1075)`. This lies halfway between zero and the smallest positive
#' double, `2^(-1074)`. Rounding during the calculation can lead to
#' either result across platforms. Only a zero result triggers a warning.
#' Use `log.p = TRUE` to obtain the log probability, `-1075 * log(2)`.
#'
#' Each absolute score and the sum of the largest `sum(treatment)` absolute
#' scores must be below `2^53` to keep sum comparisons exact. The bound
#' applies across all units even when randomization is stratified.
#' @seealso [exact_rank_sums()], [fastperm_spa_linear()]
#' @examples
#' # Eight of ten pairs have the higher score treated.
#' y <- rep(1:0, 10)
#' z <- c(rep(1:0, 8), rep(0:1, 2))
#' b <- rep(1:10, each = 2)
#' exact_linear_tail(y, z, b)  # 56/1024 including the 45 ties
#' exact_linear_tail(y, z, b, lower.tail = TRUE, log.p = TRUE)
#' @export
exact_linear_tail <- function(score, treatment, strata = NULL,
                              lower.tail = FALSE, log.p = FALSE,
                              max_states = 100000, max_array_bytes = 2^21) {
  .exact_linear_tail(score, treatment, strata, lower.tail = lower.tail,
                     log.p = log.p, max_states = max_states,
                     max_array_bytes = max_array_bytes)
}

# Keep storage diagnostics private for comparisons of the two tables.
.exact_linear_tail <- function(score, treatment, strata = NULL,
                               lower.tail = FALSE, max_states = 100000,
                               max_array_bytes = 2^21, diagnostics = FALSE,
                               log.p = FALSE) {
  if (!is.logical(log.p) || length(log.p) != 1L || is.na(log.p)) {
    stop("`log.p` must be TRUE or FALSE.", call. = FALSE)
  }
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
                  as.integer(max_array_bytes), diagnostics, log.p)
  if (!log.p && result[1L] == 0) {
    warning("The positive tail probability rounded to zero. Use log.p = TRUE.",
            call. = FALSE)
  }
  if (!diagnostics) {
    return(result)
  }
  bytes <- result[2L]
  storage <- if (bytes < 0) { "none" } else if (bytes == 0) { "map" } else { "array" }
  out <- list(p.value = result[1L], storage = storage, array_bytes = max(0, bytes))
  if (log.p) {
    names(out)[1L] <- "log.p.value"
  }
  out
}
