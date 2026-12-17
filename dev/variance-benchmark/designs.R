# Retain the tied outcomes and block compositions of pair-benchmark.
# Use fewer pairs in mixed because the public R sampler visits each
# nonidentical block separately. The no-pair design keeps 10,000 units.
study <- function(name) {
  pairs <- switch(name, mixed = 250, pairs = 1000, 0)
  groups <- switch(name, mixed = 1, other = 20, 0)
  if (name == "complete") {
    block <- NULL
    z <- as.integer(seq_len(2049) <= 820)
  } else {
    widths <- c(rep(2L, pairs), rep(c(3, 3, 56, 57, 58, 100, 100, 123), groups))
    counts <- c(rep(1L, pairs), rep(c(1, 2, 12, 19, 29, 10, 90, 87), groups))
    block <- factor(rep(seq_along(widths), widths))
    z <- as.integer(sequence(widths) <= rep(counts, widths))
  }
  set.seed(63)
  y <- as.numeric(3 - sample.int(5, length(z), replace = TRUE))
  list(y = y, z = z, block = block)
}

generator <- function(a, method, B, size) {
  if (is.null(a$block)) {
    return(complete_randomization_batches(length(a$z), sum(a$z), B, size,
                                          "integer", method))
  }
  blocked_randomization_batches(a$z, a$block, B, size, "integer", method)
}

run_task <- function(a, method, B, size, task) {
  fun <- switch(task, labels = NULL, test = difference, stop("Unknown task"))
  draw <- generator(a, method, B, size)
  consume(draw, a$y, a$z, B, fun)
}
