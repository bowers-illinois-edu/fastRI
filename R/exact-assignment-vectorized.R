# For each varying block, store rows of the smaller arm. The counts
# alternative stores only the numbers of ways to finish a choice.
vectorized_assignments <- function(treatment, id, blocks, sizes, counts,
                                   total, n, batch_size, storage, method) {
  choices <- vapply(seq_along(blocks), function(b) {
    assignment_count(sizes[b], counts[b], total)
  }, numeric(1))
  methods <- rep("lists", length(blocks))
  if (method == "hybrid") {
    methods[choices > batch_size] <- "counts"
  }

  # Preserve fixed blocks. In the others we will switch just the rows
  # in the smaller arm, choosing treated rows when the arms tie.
  controls <- counts > sizes - counts
  k <- pmin(counts, sizes - counts)
  template <- as.numeric(treatment)
  storage.mode(template) <- storage
  tables <- vector("list", length(blocks))
  for (b in seq_along(blocks)) {
    rows <- blocks[[b]]
    template[rows] <- as.integer(controls[b])
    if (methods[b] == "lists") {
      tables[[b]] <- if (k[b] == 1L) {
        matrix(rows, nrow = 1L)
      } else {
        utils::combn(rows, k[b])
      }
    } else {
      tables[[b]] <- completion_counts(sizes[b], k[b])
    }
  }

  done <- 0
  draw <- function(k = batch_size) {
    check_request(k, batch_size)
    if (k == 0) {
      return(matrix(vector(storage, 0L), nrow = n, ncol = 0L))
    }
    if (done == total) { return(NULL) }
    size <- min(k, total - done)
    batch <- matrix(template, nrow = length(template), ncol = size)
    offsets <- (seq_len(size) - 1) * length(template)
    index <- done + seq_len(size) - 1
    for (b in seq_along(blocks)) {
      # The first block cycles fastest. Count from zero across batches.
      q <- choices[b]
      position <- index %% q
      index <- index %/% q
      # Complementing two distinct sets switches membership at the
      # first differing row. Reverse control choices in this block
      # to keep treated choices in the order used by CMRSS.
      if (controls[b]) { position <- q - 1 - position }
      selected <- if (methods[b] == "lists") {
        tables[[b]][, position + 1, drop = FALSE]
      } else {
        rows_from_counts(blocks[[b]], tables[[b]], q, position)
      }
      at <- as.vector(selected) + rep(offsets, each = nrow(selected))
      batch[at] <- as.integer(!controls[b])
    }
    # Assign entire schools before restoring the original pupil rows.
    if (!is.null(id)) { batch <- batch[id, , drop = FALSE] }
    done <<- done + size
    batch
  }
  attr(draw, "block_methods") <- methods
  draw
}

completion_counts <- function(n, k) {
  # With r members left to choose, we need choose(t, r) for t from
  # r - 1 to n - k + r. Each cumulative sum gives the next row of
  # counts. All entries are whole numbers at most choose(n, k).
  cuts <- vector("list", k)
  if (k > 1L) {
    values <- as.double(0:(n - k + 1L))
    for (r in 2:k) {
      values <- cumsum(values)
      cuts[[r]] <- values
    }
  }
  cuts
}

rows_from_counts <- function(rows, cuts, q, position) {
  n <- length(rows)
  k <- length(cuts)
  if (k == 1L) { return(matrix(rows[position + 1], nrow = 1L)) }
  selected <- matrix(0L, nrow = k, ncol = length(position))

  # Count from the end so the cut points increase. Exactly choose(t, r)
  # sets use only the last t rows. If that many sets fit before our
  # reverse position but choose(t + 1, r) do not, we need row n - t.
  reverse <- q - 1 - position
  for (r in k:2) {
    i <- findInterval(reverse, cuts[[r]])
    t <- i + r - 2L
    selected[k - r + 1L, ] <- rows[n - t]
    reverse <- reverse - cuts[[r]][i]
  }
  selected[k, ] <- rows[n - reverse]
  selected
}
