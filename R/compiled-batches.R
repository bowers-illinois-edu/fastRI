check_sampler <- function(sampler, choices = c("R", "cpp", "cpp_smaller",
                                              "cpp_auto", "cpp_rule", "cpp_grouped")) {
  if (!is.character(sampler) || length(sampler) != 1L ||
      !sampler %in% choices) {
    stop("`sampler` must be one of ", paste(choices, collapse = ", "),
         ".", call. = FALSE)
  }
}

# Use the registered symbols directly for assignments and sums. Looking
# them up at draw time also lets a saved generator resume in a new session.
compiled_draw <- function(sampler, rows, widths, counts, size, integers, scores) {
  if (sampler == "cpp_grouped") {
    return(.Call(C_grouped_batch, rows, widths, counts, size, integers, scores))
  }
  if (sampler == "cpp_rule") {
    return(.Call(C_rule_batch, rows, widths, counts, size, integers, scores))
  }
  if (sampler == "cpp_auto") {
    return(.Call(C_auto_batch, rows, widths, counts, size, integers, scores))
  }
  if (sampler == "cpp_smaller") {
    return(.Call(C_smaller_batch, rows, widths, counts, size, integers, scores))
  }
  if (sampler == "cpp_pairs") {
    return(.Call(C_pair_batch, rows, widths, counts, size, integers, scores))
  }
  .Call(C_assignment_batch, rows, widths, counts, size, integers, scores)
}

# Prepare the block layout once, including fixed blocks. With a single
# block the rows already occur in order and we need no index vector.
compiled_batches <- function(rows, widths, counts, nperm, batch_size, storage,
                             sampler = "cpp") {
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
    result <- compiled_draw(sampler, rows, widths, counts, as.integer(size),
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
