#' Draw treatment assignments for whole clusters
#'
#' Supply one row per person. We draw treatment once per cluster and
#' return each person's assignment in the original row order. For example,
#' when schools are randomized, all pupils in a school receive the same
#' treatment. The number of treated pupils can vary across assignments.
#'
#' @param treatment Observed zero or one (or logical) per person, constant
#'   within each cluster.
#' @param clusters Nonmissing cluster identifiers, one per person. Each
#'   identifier must refer to a single cluster across the entire study.
#' @param nperm Total number of independent assignments to draw.
#' @param strata Optional nonmissing block labels, one per person. Each
#'   cluster must be in a single block. Omit for complete randomization.
#' @param batch_size Maximum columns per call. The default allows one
#'   million person-by-assignment entries or at least one column.
#' @param storage Return zeros and ones as `"double"` or `"integer"`.
#' @param sampler Any [blocked_randomization_batches()] sampler. The
#'   default is `"R"`. All C++ samplers require R's Rejection method.
#' @return A function with the same request and storage rules as
#'   [blocked_randomization_batches()]. Each column gives one assignment
#'   with one row per person.
#' @details
#' We draw a uniform subset of the observed number of treated clusters
#' in each block independently. Without blocks we hold the overall number
#' of treated clusters fixed. We order clusters by first appearance.
#' With the same seed and sampler, drawing on just those first rows
#' with [blocked_randomization_batches()] gives the same assignments.
#'
#' Use [sample_rank_sums()] with the same `clusters` and C++ sampler
#' to sum individual scores without creating a label matrix. To weight
#' schools equally using school means, supply one row per school to
#' the ordinary assignment generator and compute the statistic separately.
#' @examples
#' school <- c("A", "B", "A", "C", "D", "C", "C")
#' z <- c(1, 0, 1, 0, 1, 0, 0)
#' draw <- cluster_randomization_batches(z, school, 10)
#' colSums(draw())
#'
#' # Randomize one school per district.
#' district <- c(1, 1, 1, 2, 2, 2, 2)
#' set.seed(781)
#' draw <- cluster_randomization_batches(z, school, 10, district,
#'                                       sampler = "cpp_grouped")
#' Z <- draw()
#' set.seed(781)
#' sums <- sample_rank_sums(1:7, z, 10, district, "cpp_grouped", school)
#' stopifnot(identical(sums, crossprod(Z, 1:7)))
#' @export
cluster_randomization_batches <- function(treatment, clusters, nperm, strata = NULL,
                                          batch_size = max(1, floor(1e6 / length(treatment))),
                                          storage = "double", sampler = "R") {
  design <- cluster_design(treatment, clusters, strata)
  draw <- blocked_randomization_batches(design$treatment, design$strata, nperm,
                                         batch_size, storage, sampler)
  function(k = batch_size) {
    assignment <- draw(k)
    if (is.null(assignment)) { return(NULL) }
    assignment[design$id, , drop = FALSE]
  }
}

cluster_design <- function(treatment, clusters, strata) {
  n <- length(treatment)
  if (is.null(strata)) { strata <- rep.int(1L, n) }
  check_design_vectors(treatment, strata)
  if (length(clusters) != n || !is.atomic(clusters) || !is.null(dim(clusters)) ||
      anyNA(clusters)) {
    stop("Supply one nonmissing cluster identifier per person.", call. = FALSE)
  }
  # Use the stored identifiers directly. Converting numeric labels to
  # character can merge different schools with long numeric IDs.
  if (is.double(clusters)) { clusters <- unclass(clusters) }
  if (is.double(strata)) { strata <- unclass(strata) }
  first <- which(!duplicated(clusters))
  id <- match(clusters, clusters[first])
  if (any(treatment != treatment[first][id])) {
    stop("Each cluster must have only one treatment assignment.", call. = FALSE)
  }
  if (any(strata != strata[first][id])) {
    stop("Each cluster must belong to only one block in `strata`.", call. = FALSE)
  }
  list(id = id, treatment = treatment[first], strata = strata[first])
}

cluster_totals <- function(scores, id, blocks, counts) {
  # Check each person's score before aggregation. Cancellation could
  # otherwise hide fractions or an unsafe sum of absolute scores.
  check_exact_scores(scores, 0)
  if (nrow(scores) * max(abs(scores)) >= 2^53) {
    magnitude <- rowsum(abs(scores), id, reorder = FALSE)
    for (j in seq_len(ncol(scores))) {
      largest <- 0
      for (b in which(counts > 0)) {
        x <- magnitude[blocks[[b]], j]
        # A block contributes at most its k largest cluster totals.
        k <- counts[b]
        if (k < length(x)) {
          pos <- length(x) - k + 1L
          x <- sort.int(x, partial = pos)[pos:length(x)]
        }
        largest <- largest + sum(x)
        if (largest >= 2^53) {
          stop("A treated sum of absolute scores can reach 2^53.", call. = FALSE)
        }
      }
    }
  }
  rowsum(scores, id, reorder = FALSE)
}
