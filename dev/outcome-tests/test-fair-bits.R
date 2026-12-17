# Proposed C++ option for blocks with exactly half the units treated.
# Run with --reference-only to check the design before implementation.
reference_only <- "--reference-only" %in% commandArgs(trailingOnly = TRUE)
RNGkind("Mersenne-Twister", sample.kind = "Rejection")
if (!reference_only) {
  source("dev/outcome-tests/direct.R")
}

# For two treated out of four, enumerate all 16 preliminary assignments.
# A correction changes just enough labels to reach two treated. Among
# the six legal pairs, every closest pair is equally likely because we
# choose uniformly among the units still eligible to switch.
starts <- as.matrix(expand.grid(rep(list(0:1), 4)))
pairs <- combn(4, 2, function(rows) { as.numeric(1:4 %in% rows) })
# There are one, three or six possible final pairs per start. Count in
# sixths because adding six copies of 1/6 can round below one in R.
sixths <- t(apply(starts, 1, function(start) {
  changes <- colSums(pairs != start)
  possible <- changes == abs(sum(start) - 2)
  stopifnot(sum(possible) %in% c(1, 3, 6))
  possible * (6 / sum(possible))
}))
stopifnot(all(rowSums(sixths) == 6))
prob <- colSums(sixths) / (16 * 6)
stopifnot(all(prob == 1/6))

# Y = 1, 2, 3, 4. Treating units 1 and 4 ties treating 2 and 3 for
# the sum. Only the first pair has a range of three. A caller must
# be able to distinguish these assignments even when their sums tie.
sums <- drop(crossprod(1:4, pairs))
ranges <- apply(pairs, 2, function(z) { diff(range(which(z == 1))) })
stopifnot(isTRUE(all.equal(sum(prob[sums >= 5]), 4/6)),
          isTRUE(all.equal(sum(prob[ranges >= 3]), 1/6)))

# Independent R reference for the proposed stream. Read 30 binary digits
# per random integer, lowest digit first. Discard unused digits. Record
# rejected attempts so the fixtures exercise retries as well as both
# directions of correction. Fixed blocks require no random draws.
reference_block <- function(n, m) {
  if (m == 0 || m == n) {
    return(rep(as.numeric(m == n), n))
  }
  if (2 * m != n) {
    # With two treated out of five the existing decoder lists binary
    # masks in increasing order, so we can check it without calling C++.
    if (n == 5 && m == 2) {
      masks <- c(3, 5, 6, 9, 10, 12, 17, 18, 20, 24)
      mask <- masks[sample.int(10, 1, replace = TRUE)]
      return(as.numeric(intToBits(mask)[1:5]))
    }
    stopifnot(n > 56)
    return(as.numeric(seq_len(n) %in% sample.int(n, m)))
  }
  words <- sample.int(2^30, ceiling(n/30), replace = TRUE) - 1L
  bits <- matrix(as.numeric(intToBits(words)), nrow = 32)
  z <- bits[1:30, , drop = FALSE][seq_len(n)]
  delta <- m - sum(z)
  retries <- 0L
  start <- z
  switched <- integer(0)
  while (sum(z) != m) {
    row <- sample.int(n, 1L, replace = TRUE)
    if (z[row] == as.numeric(delta < 0)) {
      z[row] <- 1 - z[row]
      switched <- c(switched, row)
    } else {
      retries <- retries + 1L
    }
  }
  attr(z, "delta") <- delta
  attr(z, "retries") <- retries
  attr(z, "start") <- start
  attr(z, "switched") <- switched
  z
}

# A seed fixes every simulated assignment. Check the random state after
# each request in case the caller stops early. A final batch of one
# must still reach the caller as a matrix when requesting assignments.
check_design <- function(z, block, y, B, seed, sizes) {
  groups <- split(seq_along(z), block, drop = TRUE)
  expected <- matrix(0, length(z), B)
  states <- vector("list", B)
  set.seed(seed)
  initial <- .Random.seed
  for (j in seq_len(B)) {
    for (rows in groups) {
      expected[rows, j] <- reference_block(length(rows), sum(z[rows]))
    }
    states[[j]] <- .Random.seed
  }
  for (rows in groups) {
    stopifnot(all(colSums(expected[rows, , drop = FALSE]) == sum(z[rows])))
  }
  # Use the same order of addition for observations and simulations.
  # R's sum() may use extra precision for the decimal example.
  order <- unlist(groups, use.names = FALSE)
  score <- function(column) {
    selected <- order[column[order] == 1]
    Reduce(`+`, y[selected], init = 0)
  }
  observed <- score(z)
  scores <- apply(expected, 2, score)
  if (!reference_only) {
    for (size in sizes) {
      for (direct in c(FALSE, TRUE)) {
        set.seed(seed)
        if (direct) {
          draw <- direct_batches(z, block, y, B, size, sampler = "fair_bits")
          stopifnot(identical(attr(draw, "observed"), observed))
        } else {
          draw <- subset_batches(z, block, B, size, sampler = "fair_bits")
        }
        stopifnot(identical(.Random.seed, initial))
        for (first in seq.int(1, B, by = size)) {
          last <- min(first + size - 1, B)
          cols <- first:last
          actual <- draw()
          if (direct) {
            stopifnot(identical(actual, scores[cols]),
                      identical(actual >= observed, scores[cols] >= observed))
          } else {
            stopifnot(identical(actual, expected[, cols, drop = FALSE]))
          }
          stopifnot(identical(.Random.seed, states[[last]]))
        }
        stopifnot(is.null(draw()), identical(.Random.seed, states[[B]]))
      }
    }
  }
  list(Z = expected, scores = scores, observed = observed)
}

set.seed(711)
attempts <- replicate(100, {
  x <- reference_block(4, 2)
  c(attr(x, "delta"), attr(x, "retries"))
})
stopifnot(setequal(attempts[1, ], -2:2), any(attempts[2, ] > 0))
small <- check_design(c(1, 0, 0, 1), rep(1, 4), 1:4, 100, 711, c(1, 9, 100))
stopifnot(setequal(drop(crossprod(2^(0:3), small$Z)), drop(crossprod(2^(0:3), pairs))))

# Exercise each possible correction without requiring a special C++
# testing interface. For each start, classify seeded draws by the order
# of the rows actually switched. Use just one draw per distinct path.
# Proposals of ineligible rows and retries do not change this order.
path <- function(start, switched) {
  paste(c(start, switched), collapse = "")
}
set.seed(715)
keys <- character(4096)
columns <- matrix(0, 4, length(keys))
for (j in seq_along(keys)) {
  x <- reference_block(4, 2)
  keys[j] <- path(attr(x, "start"), attr(x, "switched"))
  columns[, j] <- x
}
state <- .Random.seed
if (!reference_only) {
  set.seed(715)
  draw <- subset_batches(c(1, 0, 0, 1), rep(1, 4), length(keys), length(keys),
                         sampler = "fair_bits")
  actual <- draw()
  stopifnot(identical(actual, columns), identical(.Random.seed, state))
  columns <- actual
}

# The order in which four rows first appear is a uniform permutation.
# Every order determines which eligible rows switch. Give each of the
# 16 x 24 possibilities equal weight regardless of its sample frequency.
orders <- as.matrix(expand.grid(rep(list(1:4), 4)))
orders <- orders[apply(orders, 1, function(x) { !anyDuplicated(x) }), ]
stopifnot(nrow(orders) == 24)
counts <- integer(6)
for (i in seq_len(nrow(starts))) {
  start <- starts[i, ]
  delta <- 2 - sum(start)
  for (j in seq_len(nrow(orders))) {
    proposed <- orders[j, ]
    eligible <- proposed[start[proposed] == as.numeric(delta < 0)]
    switched <- head(eligible, abs(delta))
    index <- match(path(start, switched), keys)
    stopifnot(!is.na(index))
    pair <- which(colSums(pairs != columns[, index]) == 0)
    stopifnot(length(pair) == 1)
    counts[pair] <- counts[pair] + 1L
  }
}
stopifnot(all(counts == 16 * 24 / 6))

# One less and one more pair than a multiple of 30 expose stray digits.
# Complete randomization must also work at the actual benchmark size.
for (n in c(58L, 60L, 62L, 100000L)) {
  result <- check_design(rep(0:1, n/2), rep(1, n), seq_len(n), 7, 712, c(1, 3, 7))
}

# Two equal blocks must receive independent corrections. Interleave rows
# and reverse the first two factor levels. Include a fixed treated block,
# a fixed control block and an unequal allocation of 17 out of 61.
block <- factor(rep(c("a", "b", "c", "d", "e"), 62), levels = c("b", "a", "c", "d", "e"))
block <- block[-length(block)]
z <- numeric(length(block))
z[block == "a"] <- z[block == "b"] <- rep(1:0, 31)
z[block == "c"] <- 1
z[which(block == "e")[23:39]] <- 1
mixed <- check_design(z, block, seq_along(z), 37, 713, c(1, 9, 37))
stopifnot(any(mixed$scores < mixed$observed), any(mixed$scores > mixed$observed))

# The five-unit block must leave the next pair on the original stream.
small_mixed <- check_design(c(1, 0, 1, 0, 0, 1, 0, 0, 1),
                            rep(1:3, c(2, 5, 2)), 1:9, 37, 716, c(9, 37))

# All outcomes within a pair agree. Summing the observation in row
# order instead of block order would change its last digit.
reversed <- check_design(rep(1:0, each = 3), rep(3:1, 2),
                         rep(c(0.1, 0.2, 0.3), 2), 37, 717, c(9, 37))
stopifnot(all(reversed$scores == ((0.3 + 0.2) + 0.1)),
          all(reversed$scores == reversed$observed))

# The observed sum can only be reached when all three nonzero values
# are treated. The order in which we switch units must not affect ties.
ties <- check_design(rep(1:0, each = 30), rep(1, 60), c(0.1, 0.2, 0.3, rep(0, 57)),
                     100, 714, c(9, 100))
hit <- colSums(ties$Z[1:3, ]) == 3
stopifnot(any(hit), any(!hit), identical(ties$scores == ties$observed, hit),
          identical(ties$scores >= ties$observed, hit))
