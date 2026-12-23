# Each column draws independently within every stratum, conditional on
# its observed treated count. Draw in column order so changing the batch
# size cannot change which random numbers go to which assignment.
#' @rdname assignment_batches
#' @export
blocked_randomization_batches <- function(treatment, strata, nperm,
                                          batch_size = max(1, floor(1e6 / length(treatment))),
                                          storage = "double", sampler = "R") {
  n <- length(treatment)
  blocks <- assignment_blocks(treatment, strata)
  if (!is_count(nperm)) {
    stop("`nperm` must be a nonnegative whole number.", call. = FALSE)
  }
  check_batch_size(batch_size)
  check_storage(storage)
  check_sampler(sampler, c("R", "cpp", "cpp_pairs", "cpp_smaller", "cpp_auto",
                           "cpp_rule", "cpp_grouped"))
  # Only cpp_pairs is unavailable through complete randomization.
  # All other samplers handle a single pair the same way in either call.
  if (length(blocks) == 1L && sampler != "cpp_pairs") {
    return(complete_randomization_batches(n, sum(treatment), nperm, batch_size,
                                          storage, sampler))
  }

  counts <- vapply(blocks, function(rows) { sum(treatment[rows]) }, numeric(1))
  if (sampler != "R") {
    return(compiled_batches(unlist(blocks, use.names = FALSE), lengths(blocks),
                            counts, nperm, batch_size, storage, sampler))
  }
  # Fixed blocks keep their observed labels and consume no random numbers.
  varies <- counts > 0 & counts < lengths(blocks)
  blocks <- blocks[varies]
  # We index both vectors by position. Drop names once so R need not
  # copy a block label for each subset draw.
  counts <- unname(counts[varies])
  widths <- lengths(blocks, use.names = FALSE)
  template <- as.numeric(treatment)
  template[unlist(blocks, use.names = FALSE)] <- 0
  storage.mode(template) <- storage

  # If every varying block has the same design, one call to sample.int()
  # can choose a subset for every block in every column of the batch.
  # The total number of choices can exceed R's integer limit even when
  # the caller requests only a single column at a time.
  remaining <- as.double(nperm)
  patterns <- NULL
  if (length(blocks) > 0 && all(widths == widths[1]) && all(counts == counts[1])) {
    patterns <- block_patterns(widths[1], counts[1], length(blocks) * remaining)
    if (!is.null(patterns)) {
      storage.mode(patterns) <- storage
      rows <- unlist(blocks, use.names = FALSE)
    }
  }

  function(k = batch_size) {
    check_request(k, batch_size)
    if (k == 0) {
      return(matrix(vector(storage, 0L), nrow = n, ncol = 0L))
    }
    if (remaining == 0) {
      return(NULL)
    }
    size <- min(remaining, k)
    draws <- matrix(template, nrow = n, ncol = size)
    if (!is.null(patterns)) {
      # The first group of choices fills the first assignment. The row
      # indices put interleaved units back in their original positions.
      choices <- sample.int(ncol(patterns), length(blocks) * size, replace = TRUE)
      draws[rows, ] <- patterns[, choices, drop = FALSE]
    } else {
      for (j in seq_len(size)) {
        for (b in seq_along(blocks)) {
          selected <- sample.int(widths[b], counts[b], replace = FALSE)
          draws[blocks[[b]][selected], j] <- 1L
        }
      }
    }
    remaining <<- remaining - size
    draws
  }
}

# Preserve the order of units and factor levels across both ways of
# scoring a draw. A change of block order would change the seeded draws.
check_design_vectors <- function(treatment, strata) {
  n <- length(treatment)
  if (n == 0 || !is.null(dim(treatment)) ||
      !(is.numeric(treatment) || is.logical(treatment)) ||
      !all(treatment %in% 0:1)) {
    stop("`treatment` must be a nonempty vector of zeros and ones.", call. = FALSE)
  }
  if (length(strata) != n || !is.atomic(strata) || !is.null(dim(strata)) ||
      anyNA(strata)) {
    stop("`strata` must give one nonmissing block label per unit.", call. = FALSE)
  }
}

assignment_blocks <- function(treatment, strata) {
  check_design_vectors(treatment, strata)
  # split(..., drop = TRUE) refactors the labels and drops rows in
  # the explicit NA level. Use the stored codes to keep that block
  # in level order. We already rejected missing codes above.
  if (is.factor(strata) && anyNA(levels(strata))) {
    strata <- unclass(strata)
  }

  # split() converts numeric labels to text. Distinct IDs such as
  # 1e15 and 1e15 + 1 can then form a single block. Use integer
  # positions in numeric order to preserve existing seeded draws.
  if (is.double(strata)) {
    strata <- unclass(strata)
    strata <- match(strata, sort(unique(strata)))
  } else if (is.complex(strata)) {
    # Keep factor()'s order for seeded draws, but match both stored
    # components before conversion to text can merge blocks.
    labels <- unique(strata)
    ids <- unclass(strata)
    strata <- match(ids, unclass(labels)[order(labels)])
    # A custom unique() can combine distinct IDs. An unmatched ID
    # would cause split() to omit that unit from the experiment.
    if (anyNA(strata)) {
      strata <- match(ids, sort(unique(ids)))
    }
  }
  split(seq_along(treatment), strata, drop = TRUE)
}

# List subsets only if the table fits in a million entries and we will
# make at least as many choices as there are patterns. Otherwise sample
# directly, even if the number of possible subsets overflows a double.
block_patterns <- function(width, treated, choices) {
  count <- choose(width, treated)
  if (count > choices || width * count > 1e6) {
    return(NULL)
  }
  utils::combn(width, treated, FUN = function(selected) {
    as.numeric(seq_len(width) %in% selected)
  })
}
