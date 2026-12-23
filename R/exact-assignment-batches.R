#' List every treatment assignment in batches
#'
#' Get each possible assignment once, including the observed assignment.
#' For each column, compute the statistic for that assignment. Complete
#' randomization, independent randomization within blocks, and randomization
#' of whole clusters with or without blocks are supported.
#'
#' @param treatment Observed zeros and ones or logical values, one per
#'   input row. With clusters, all members must have the same treatment.
#' @param ... Must be empty. Name every argument after `treatment` so that
#'   cluster identifiers cannot be mistaken for block labels.
#' @param strata Optional block labels, one per input row. Omit for
#'   complete randomization.
#' @param clusters Optional cluster identifiers, one per input row.
#'   Each ID must identify one cluster across the study. Each cluster
#'   must belong to a single block.
#' @param batch_size Maximum columns per call. The default allows up to
#'   1,024 columns and targets at most one million matrix entries, with
#'   a minimum of one column.
#' @param storage Return zeros and ones as `"double"` or `"integer"`.
#' @param max_assignments Maximum number of assignments in the full design.
#' @param max_labels Maximum number of input rows times the total number
#'   of assignments, including repeated labels for members of a cluster.
#' @param max_batch_bytes Maximum bytes for the entries in one returned
#'   matrix. This excludes temporary copies and other working memory.
#' @return A function `draw(k = batch_size)`. For a positive whole number
#'   `k` up to `batch_size`, it returns a matrix with the next `k` columns,
#'   or all remaining columns if fewer remain, then `NULL` on subsequent
#'   positive requests. Each row corresponds to an input row in its original
#'   position. Even at the end, `draw(0)` returns a zero-column matrix
#'   without advancing.
#' @details
#' We hold the observed number of treated units fixed within each block.
#' Without blocks we hold the overall number fixed. With clusters we count
#' treated clusters, so the number of treated people can vary. We keep all
#' rows in blocks where everyone or no one received treatment.
#' For block and cluster labels, use character, numeric, logical or
#' complex vectors or factors. Convert raw bytes to integers first.
#' Missing labels are an error. An explicit factor level created by
#' `addNA()` defines a group even when its label is `NA`.
#'
#' For an equally weighted exact test, each subset of the required size
#' must be equally likely within its block, independently across blocks.
#' Process every column. Do not add the observed assignment again or
#' treat the first batch as a random sample. No random numbers are used.
#'
#' Within a block the sets of treated units follow [utils::combn()] order
#' using input positions. Clusters are numbered by first appearance.
#' The first varying block cycles through all its choices before the next
#' block changes. Creating a new generator with the same inputs restarts
#' the sequence. Changing the batch size preserves that sequence.
#'
#' @section Choosing a batch size:
#' Start with the default. A smaller `batch_size` reduces the space needed
#' for a full batch. Each entry takes eight bytes as a double or four as
#' an integer. A larger batch can reduce the number of calls. Neither
#' change reduces the total number of assignments or labels. All three
#' limits are checked before you can request a batch. Exceeding a limit
#' gives an error. See `vignette("exact-assignment-batches", package = "fastRI")`.
#' @seealso [blocked_randomization_batches()] and
#'   [cluster_randomization_batches()] for independent draws,
#'   [assignment_batches()] for replaying a supplied matrix.
#' @examples
#' # Choose one school in each district. The rows represent pupils.
#' school <- c("A", "A", "B", "C", "D", "D")
#' district <- c(1, 1, 1, 2, 2, 2)
#' z <- c(0, 0, 1, 0, 1, 1)
#' # All four assignments fit by default. Request three to show
#' # how to include the short final batch in the same upper tail.
#' draw <- exact_assignment_batches(z, strata = district,
#'                                  clusters = school, batch_size = 3)
#' hits <- total <- 0
#' repeat {
#'   Z <- draw()
#'   if (is.null(Z)) { break }
#'   hits <- hits + sum(colSums(Z) >= sum(z))
#'   total <- total + ncol(Z)
#' }
#' hits / total  # 3/4, including both ties
#' @export
exact_assignment_batches <- function(
    treatment, ..., strata = NULL, clusters = NULL,
    batch_size = min(1024, max(1, floor(1e6 / length(treatment)))),
    storage = "double", max_assignments = 1e5, max_labels = 5e7,
    max_batch_bytes = 64 * 1024^2) {
  # The same vector of labels could be valid as either strata or clusters
  # but imply different experiments. Reject unnamed and misspelled options.
  if (...length() != 0L) {
    stop("Name all arguments after `treatment` in full, including `strata` and `clusters`.",
         call. = FALSE)
  }
  draw <- .exact_assignment_batches(
    treatment, strata = strata, clusters = clusters, batch_size = batch_size,
    storage = storage, max_assignments = max_assignments, max_labels = max_labels,
    max_batch_bytes = max_batch_bytes, method = "hybrid"
  )
  # The private diagnostic is for comparing algorithms during development.
  attr(draw, "block_methods") <- NULL
  draw
}

# These are work limits for one full pass and a byte
# limit for the returned matrix. They do not bound the caller's workspace.
.exact_assignment_batches <- function(treatment, strata = NULL, clusters = NULL,
                                      batch_size = max(1, floor(1e6 / length(treatment))),
                                      storage = "double", max_assignments = 1e5,
                                      max_labels = 5e7, max_batch_bytes = 64 * 1024^2,
                                      method = "reviewed") {
  # The default batch size divides by the number of input rows.
  # Diagnose an empty treatment vector before evaluating that default.
  n <- length(treatment)
  if (n == 0L) {
    stop("`treatment` must be a nonempty vector of zeros and ones.", call. = FALSE)
  }
  check_batch_size(batch_size)
  check_storage(storage)
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("reviewed", "lists", "hybrid")) {
    stop("Unknown assignment method.", call. = FALSE)
  }
  check_enumeration_limit(max_assignments, "max_assignments")
  check_enumeration_limit(max_labels, "max_labels")
  check_enumeration_limit(max_batch_bytes, "max_batch_bytes")
  if (n > .Machine$integer.max) {
    stop("Too many rows for an assignment matrix.", call. = FALSE)
  }

  # addNA() gives an explicit NA level its own integer code. Use the
  # codes before checking clusters and splitting blocks so split() cannot
  # drop that level. A missing code remains NA and fails validation.
  if (is.factor(strata)) { strata <- unclass(strata) }
  if (is.factor(clusters)) { clusters <- unclass(clusters) }

  # Count treated assignment units. Expand each column to the original
  # rows only after choosing the schools within each district.
  id <- NULL
  if (!is.null(clusters)) {
    design <- cluster_design(treatment, clusters, strata)
    id <- design$id
    treatment <- design$treatment
    strata <- design$strata
  } else if (is.null(strata)) {
    strata <- rep.int(1L, n)
  }
  blocks <- assignment_blocks(treatment, strata)
  sizes <- lengths(blocks, use.names = FALSE)
  counts <- vapply(blocks, function(i) { sum(treatment[i]) }, numeric(1),
                   USE.NAMES = FALSE)
  # Keep the observed labels in fixed blocks. They contribute one choice.
  varies <- counts > 0 & counts < sizes
  blocks <- unname(blocks[varies])
  sizes <- sizes[varies]
  counts <- as.integer(counts[varies])

  total <- assignment_count(sizes, counts, max_assignments)
  if (total * n > max_labels) {
    stop("The full set of assignments would exceed max_labels.", call. = FALSE)
  }
  width <- min(batch_size, total)
  if (width > .Machine$integer.max) {
    stop("Too many columns for an assignment matrix.", call. = FALSE)
  }
  bytes <- if (storage == "integer") { 4 } else { 8 }
  if (bytes * n * width > max_batch_bytes) {
    stop("One assignment batch would exceed max_batch_bytes.", call. = FALSE)
  }

  # The bounds on stored subsets and matrix indices use the default
  # work limits. Keep the original traversal for larger designs.
  if (method != "reviewed" && total <= 1e5 && total * n <= 5e7) {
    return(vectorized_assignments(treatment, id, blocks, sizes, counts,
                                  total, n, batch_size, storage, method))
  }

  # Track positions of treated units even for a treated majority so the
  # complete design agrees with combn() on the treated group.
  first <- lapply(counts, seq_len)
  positions <- first
  labels <- as.numeric(treatment)
  storage.mode(labels) <- storage
  for (b in seq_along(blocks)) {
    labels[blocks[[b]]] <- 0L
    labels[blocks[[b]][first[[b]]]] <- 1L
  }
  remaining <- total

  draw <- function(k = batch_size) {
    check_request(k, batch_size)
    if (k == 0) {
      return(matrix(vector(storage, 0L), nrow = n, ncol = 0L))
    }
    if (remaining == 0) {
      return(NULL)
    }
    size <- min(k, remaining)
    batch <- matrix(if (storage == "integer") { 0L } else { 0 }, n, size)
    # Work on local copies until the entire batch is ready.
    current <- labels
    selected <- positions
    for (j in seq_len(size)) {
      batch[, j] <- if (is.null(id)) { current } else { current[id] }
      if (j == remaining) { break }

      # Advance the first block fastest. At its last subset, return to
      # its first subset and advance the next block instead.
      for (b in seq_along(blocks)) {
        rows <- blocks[[b]]
        old <- selected[[b]]
        advance <- next_treated_subset(old, sizes[b])
        wrapped <- is.null(advance)
        if (wrapped) { advance <- first[[b]] }
        current[rows[old]] <- 0L
        current[rows[advance]] <- 1L
        selected[[b]] <- advance
        if (!wrapped) { break }
      }
    }
    positions <<- selected
    labels <<- current
    remaining <<- remaining - size
    batch
  }
  if (method != "reviewed") {
    attr(draw, "block_methods") <- "reviewed"
  }
  draw
}

next_treated_subset <- function(selected, n) {
  # Increase the rightmost position with room for all its successors.
  # The next subset fills the remaining positions consecutively.
  m <- length(selected)
  i <- m
  while (i > 0L && selected[i] == n - m + i) {
    i <- i - 1L
  }
  if (i == 0L) { return(NULL) }
  selected[i:m] <- selected[i] + seq_len(m - i + 1L)
  selected
}

check_enumeration_limit <- function(x, name) {
  if (!is_count(x) || x < 1 || x >= 2^53) {
    stop(name, " must be a positive whole number below 2^53.", call. = FALSE)
  }
}

assignment_count <- function(sizes, counts, limit) {
  # Multiply by successive binomial coefficients. At step r the new
  # factor is (n - r + 1) / r. Cancel common factors so the remaining
  # denominator divides the current count exactly. Divide first.
  total <- 1
  for (b in seq_along(sizes)) {
    n <- sizes[b]
    for (r in seq_len(min(counts[b], n - counts[b]))) {
      numerator <- n - r + 1L
      a <- numerator
      d <- r
      while (d != 0L) {
        remainder <- a %% d
        a <- d
        d <- remainder
      }
      total <- (total / (r / a)) * (numerator / a)
      # R doubles represent every integer through 2^53. Larger products
      # cannot round down to an accepted value. Counts only increase
      # because we stop at the size of the smaller arm.
      if (total > limit) {
        stop("The number of assignments would exceed max_assignments.",
             call. = FALSE)
      }
    }
  }
  total
}
