# Each column is an independent uniform subset of m out of n units.
# Draw only when asked, so callers can score and discard one batch at a time.
# Budget 8 MB for the assignment matrix by default. A single column
# may need more, but we must return at least one draw while any remain.
#' @rdname assignment_batches
#' @export
complete_randomization_batches <- function(n, m, nperm,
                                           batch_size = max(1, floor(1e6 / n)),
                                           storage = "double", sampler = "R") {
  if (!is_count(n) || n < 1 || n > .Machine$integer.max) {
    stop("`n` must be a positive number of rows.", call. = FALSE)
  }
  if (!is_count(m) || m > n) {
    stop("`m` must be a whole number of treated units from 0 to n.", call. = FALSE)
  }
  if (!is_count(nperm)) {
    stop("`nperm` must be a nonnegative whole number.", call. = FALSE)
  }
  check_batch_size(batch_size)
  check_storage(storage)
  check_sampler(sampler)
  if (sampler != "R") {
    return(compiled_batches(NULL, n, m, nperm, batch_size, storage, sampler))
  }
  # With everyone or no one treated the initial matrix is already final.
  # Shuffling a fixed block would change the caller's next random draw.
  fill <- as.integer(m == n)
  storage.mode(fill) <- storage
  varies <- m > 0 && m < n
  remaining <- as.double(nperm)
  function(k = batch_size) {
    check_request(k, batch_size)
    if (remaining == 0 && k > 0) {
      return(NULL)
    }
    size <- min(remaining, k)
    draws <- matrix(fill, nrow = n, ncol = size)
    if (varies) {
      # Fill one column at a time to avoid a matrix of indices.
      for (j in seq_len(size)) {
        treated <- sample.int(n, m, replace = FALSE)
        draws[treated, j] <- 1L
      }
    }
    remaining <<- remaining - size
    draws
  }
}
