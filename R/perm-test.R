#' Randomization test with a statistic supplied by the researcher
#'
#' Test the sharp null of no treatment effect on any unit. Supply a
#' function of the outcome data and one assignment. fastRI can list
#' all assignments or draw independently from the design.
#'
#' @param outcome A vector, matrix or data frame. Supply one entry or row
#'   per treatment label in the same order. A data frame can include
#'   covariates. fastRI passes this object unchanged to `statistic`.
#' @param treatment Observed zeros and ones or logical values.
#' @param ... Must be empty. Name all arguments after `treatment` in full.
#' @param statistic A function called as `statistic(outcome, z)` where
#'   `z` is an unnamed numeric vector of zeros and ones in input order.
#'   It must return one finite number using the same rule for every
#'   assignment. Use the supplied labels, including for any model refit.
#'   Do not draw random numbers or depend on results from earlier calls.
#' @param method Required. Use `"exact"` to enumerate or `"monte_carlo"`
#'   to sample with replacement. The method never changes automatically.
#' @param alternative Required. Use `"greater"` for values at least as
#'   large as observed, `"less"` for values at most as large or
#'   `"two.sided"` for absolute distances from `center` at least as large
#'   as the observed distance.
#' @param strata Optional block labels, one per input row. Omit for
#'   complete randomization.
#' @param clusters Optional cluster identifiers, one per input row.
#'   Each ID must identify one cluster across the study. All members
#'   must share one treatment and one block.
#' @param nperm For Monte Carlo, a positive whole number of independent
#'   draws chosen in advance, excluding the observation. Omit for exact tests.
#' @param center For two-sided tests, a finite reference value chosen
#'   independently of the observed assignment. Omit for one-sided tests.
#' @param batch_size Maximum number of assignments to generate at once.
#'   The default allows up to 1,024 columns and targets at most one
#'   million entries with a minimum of one column. Reduce it to save
#'   memory. The statistic receives one assignment per call either way.
#'
#' @details
#' Each subset of the observed treated count must be equally likely
#' within each block, independently across blocks. Without blocks the
#' same condition applies to the whole experiment. When schools are
#' randomized, fastRI holds the number of treated schools fixed and
#' repeats each school's label for its pupils. The number of treated
#' pupils can change. The researcher chooses how to weight observations.
#'
#' The test stops if a block has no treatment variation. Check the design
#' and the rows supplied to the test. A failed fit or invalid result
#' stops the test and identifies the observation or reassignment.
#' fastRI cannot verify that the statistic uses only the supplied
#' assignment or that it is defined for every possible assignment.
#'
#' Enumeration includes the observed assignment once. The limits from
#' [exact_assignment_batches()] apply (100,000 assignments, 50 million
#' labels overall and 64 MiB of entries per returned matrix).
#' Monte Carlo uses the `"cpp_rule"` sampler and requires R's
#' `sample.kind = "Rejection"`. Set the seed before calling the test
#' to reproduce draws with the same data order and random number settings.
#' With Monte Carlo the observation counts once in addition to all
#' draws, including any repeats of that assignment.
#'
#' The test compares the statistic and center as ordinary R doubles.
#' Use ordinary integer or double results. Conversion from other
#' numeric classes can lose precision. The test includes exact ties.
#' Rounding can separate mathematical ties. Exact refers to enumerating
#' all assignments. The test does not correct arithmetic in `statistic`.
#'
#' @return A list with the observed `statistic`, `p.value`, the number
#'   strictly more extreme (`more.extreme`), `ties` and `total`. The
#'   observation contributes one tie. The p-value is
#'   `(more.extreme + ties) / total`. The list also contains `method`,
#'   `alternative`, `center`, the batch size limit `batch_size`, `nperm`
#'   and `sampler`. The last two are `NULL` under enumeration.
#' @seealso [complete_randomization_batches()], [blocked_randomization_batches()],
#'   [cluster_randomization_batches()] for callers that need the assignments.
#' @examples
#' # Of four equally likely treated outcomes, 1 and 7 are both
#' # three units away from their null mean of 4. The p-value is 2/4.
#' y <- c(1, 3, 5, 7)
#' z <- c(0, 0, 0, 1)
#' treated <- function(y, z) { y[z == 1] }
#' perm_test(y, z, statistic = treated, method = "exact",
#'           alternative = "two.sided", center = mean(y))$p.value
#'
#' # One school per district. Compute the variance among pupils.
#' school <- c("A", "B", "C", "D", "B", "C", "D", "D")
#' district <- ifelse(school %in% c("A", "B"), 1, 2)
#' y <- c(0, 0, -1, 3, 2, 5, 4, 5)
#' z <- school %in% c("A", "D")
#' difference <- function(y, z) {
#'   stats::var(y[z == 1]) - stats::var(y[z == 0])
#' }
#' set.seed(731)
#' perm_test(y, z, statistic = difference, strata = district,
#'           clusters = school, method = "monte_carlo", nperm = 999,
#'           alternative = "greater")$p.value
#' @export
perm_test <- function(outcome, treatment, ..., statistic, method, alternative,
                      strata = NULL, clusters = NULL, nperm = NULL,
                      center = NULL, batch_size = NULL) {
  if (...length() != 0L) {
    stop("Name all arguments after `treatment` in full.", call. = FALSE)
  }
  if (!is.function(statistic)) {
    stop("Supply a function of outcome and treatment as `statistic`.", call. = FALSE)
  }
  check_perm_options(method, alternative, nperm, center)
  n <- length(treatment)
  if (!(is.data.frame(outcome) || is.matrix(outcome) ||
        (is.atomic(outcome) && is.null(dim(outcome)))) || NROW(outcome) != n) {
    stop("Supply an outcome vector, matrix or data frame with one row per treatment label.",
         call. = FALSE)
  }
  if (is.null(batch_size)) {
    batch_size <- min(1024, max(1, floor(1e6 / n)))
  }
  if (is.null(strata)) { strata <- rep.int(1L, n) }
  blocks <- assignment_blocks(treatment, strata)
  # Use the same representation as the generated columns even when
  # the input has names, logical values or negative zeros. A statistic
  # can distinguish -0 from 0 even though they compare equal.
  z <- as.numeric(treatment == 1)
  fixed <- vapply(blocks, function(rows) {
    all(z[rows] == z[rows[1L]])
  }, logical(1))
  if (any(fixed)) {
    rows <- blocks[[which(fixed)[1L]]]
    stop("No treatment variation in block ", as.character(strata[rows[1L]]),
         " (first row ", rows[1L], "). Check the design and input rows.",
         call. = FALSE)
  }

  sampler <- NULL
  if (method == "exact") {
    draw <- exact_assignment_batches(z, strata = strata, clusters = clusters,
                                     batch_size = batch_size)
  } else {
    sampler <- "cpp_rule"
    if (is.null(clusters)) {
      draw <- blocked_randomization_batches(z, strata, nperm, batch_size,
                                            sampler = sampler)
    } else {
      draw <- cluster_randomization_batches(z, clusters, nperm, strata,
                                            batch_size, sampler = sampler)
    }
  }
  result <- perm_counts(draw, outcome, z, statistic, alternative, center, nperm)
  c(result, list(method = method, alternative = alternative, center = center,
                 batch_size = batch_size, nperm = nperm, sampler = sampler))
}

check_perm_options <- function(method, alternative, nperm, center) {
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("exact", "monte_carlo")) {
    stop("Use method = \"exact\" or \"monte_carlo\".", call. = FALSE)
  }
  if (!is.character(alternative) || length(alternative) != 1L ||
      !alternative %in% c("greater", "less", "two.sided")) {
    stop("Use alternative = \"greater\", \"less\" or \"two.sided\".", call. = FALSE)
  }
  if (method == "exact") {
    if (!is.null(nperm)) { stop("Omit `nperm` for exact tests.", call. = FALSE) }
  } else if (!is_count(nperm) || nperm < 1 || nperm >= 2^53) {
    # We need to represent every count up to nperm + 1 exactly.
    stop("Supply a positive whole number below 2^53 for `nperm`.", call. = FALSE)
  }
  if (alternative == "two.sided") {
    if (!is.numeric(center) || length(center) != 1L || !is.finite(center)) {
      stop("Supply one finite `center` for a two-sided test.", call. = FALSE)
    }
  } else if (!is.null(center)) {
    stop("Omit `center` for one-sided tests.", call. = FALSE)
  }
}
