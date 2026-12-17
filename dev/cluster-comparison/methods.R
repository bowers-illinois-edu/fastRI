schools <- function(blocked) {
  size <- rep(6:14, length.out = 100)
  size[100] <- size[100] + 4L
  # Interleave pupils so a method that assumes sorted rows will fail.
  id <- rep(1:100, size)[order(sequence(size))]
  if (blocked) {
    target <- c(2L, 4L, 6L, 8L, 10L)
    strata <- rep(1:5, each = 20)[id]
    z <- (id - 1L) %% 20L < target[strata]
  } else {
    target <- 30L
    strata <- NULL
    z <- id <= target
  }
  list(id = id, strata = strata, z = as.integer(z), target = target)
}

assignments <- function(d, method, B) {
  if (method == "fastRI") {
    draw <- fastRI::cluster_randomization_batches(
      d$z, d$id, B, strata = d$strata, batch_size = B,
      storage = "integer", sampler = "cpp_grouped"
    )
    return(draw())
  }
  if (method == "collapsed") {
    first <- !duplicated(d$id)
    index <- match(d$id, d$id[first])
    declaration <- if (is.null(d$strata)) {
      randomizr::declare_ra(N = sum(first), m = d$target)
    } else {
      randomizr::declare_ra(blocks = d$strata[first], block_m = d$target)
    }
  } else if (method == "randomizr") {
    declaration <- if (is.null(d$strata)) {
      randomizr::declare_ra(clusters = d$id, m = d$target)
    } else {
      randomizr::declare_ra(clusters = d$id, blocks = d$strata, block_m = d$target)
    }
  } else {
    stop("Unknown method.")
  }
  G <- randomizr::obtain_permutation_matrix(declaration, maximum_permutations = B)
  if (!is.integer(G)) { storage.mode(G) <- "integer" }
  if (method == "collapsed") { G <- G[index, , drop = FALSE] }
  G
}
