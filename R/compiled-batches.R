check_sampler <- function(sampler) {
  if (!is.character(sampler) || length(sampler) != 1L ||
      !sampler %in% c("R", "cpp")) {
    stop("`sampler` must be \"R\" or \"cpp\".", call. = FALSE)
  }
}

# Prepare the block layout once, including fixed blocks. With a single
# block the rows already occur in order and we need no index vector.
compiled_batches <- function(rows, widths, counts, nperm, batch_size, storage) {
  n <- sum(widths)
  if (n > .Machine$integer.max) {
    stop("Too many units for an R matrix.", call. = FALSE)
  }
  widths <- as.integer(widths)
  counts <- as.integer(counts)
  varies <- any(counts > 0L & counts < widths)
  remaining <- as.double(nperm)
  function(k = batch_size) {
    check_request(k, batch_size)
    if (k == 0) {
      return(matrix(vector(storage, 0L), nrow = n, ncol = 0L))
    }
    if (remaining == 0) {
      return(NULL)
    }
    size <- min(remaining, k)
    if (size > .Machine$integer.max) {
      stop("Too many columns for an R matrix. Request a smaller batch.", call. = FALSE)
    }
    # The user can change the sampling method between calls. The legacy
    # Rounding method need not give all subset numbers equal probability.
    check_sampling_method(varies)
    result <- .Call(C_assignment_batch, rows, widths, counts, as.integer(size),
                    storage == "integer", NULL)
    remaining <<- remaining - size
    result
  }
}

check_sampling_method <- function(varies) {
  if (varies && RNGkind()[3L] != "Rejection") {
    stop("Use RNGkind(sample.kind = \"Rejection\") for the C++ sampler.",
         call. = FALSE)
  }
}
