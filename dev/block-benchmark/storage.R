# Benchmark only. All blocks in this comparison have 25 of 50 treated.
# Hold sample.int() calls fixed while changing how their results are stored
# and whether the vectors of block sizes and counts retain their names.
source("dev/block-benchmark/generators.R")
methods_to_time <- c("fastperm", "RItools", "matrix_named", "vector_named",
                     "matrix_plain", "vector_plain", "matrix_length")

storage_generator <- function(method, block, z, draws, batch_size) {
  if (method %in% c("fastperm", "RItools")) {
    return(existing_generator(method, block, z, draws, batch_size))
  }
  blocks <- split(seq_along(z), block, drop = TRUE)
  widths <- lengths(blocks)
  counts <- vapply(blocks, function(rows) { sum(z[rows]) }, numeric(1))
  n <- length(z)
  if (!endsWith(method, "_named")) {
    counts <- unname(counts)
    widths <- unname(widths)
  }
  if (startsWith(method, "vector")) {
    return(function(size) {
      result <- matrix(0, n, size)
      for (j in seq_len(size)) {
        column <- numeric(n)
        for (b in seq_along(blocks)) {
          selected <- sample.int(widths[b], counts[b], replace = FALSE)
          column[blocks[[b]][selected]] <- 1
        }
        result[, j] <- column
      }
      result
    })
  }
  if (method == "matrix_length") {
    return(function(size) {
      result <- matrix(0, n, size)
      for (j in seq_len(size)) {
        for (b in seq_along(blocks)) {
          rows <- blocks[[b]]
          selected <- sample.int(length(rows), counts[b], replace = FALSE)
          result[rows[selected], j] <- 1
        }
      }
      result
    })
  }
  function(size) {
    result <- matrix(0, n, size)
    for (j in seq_len(size)) {
      for (b in seq_along(blocks)) {
        selected <- sample.int(widths[b], counts[b], replace = FALSE)
        result[blocks[[b]][selected], j] <- 1
      }
    }
    result
  }
}
