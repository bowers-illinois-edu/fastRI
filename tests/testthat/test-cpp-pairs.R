# Check the public functions independently of the prototype in dev/.
# A caller who omits sampler gets R assignments but C++ rank sums.
test_that("existing calls retain their draws in a mixed study", {
  # The first pair is rows 2 and 5, the triple is rows 1, 4 and 7.
  # With two treated in the triple, R samples two unit indices.
  # C++ chooses one of (1,4), (1,7) and (4,7) in that order.
  block <- c(2, 1, 3, 2, 1, 3, 2)
  z <- c(1, 0, 1, 0, 1, 0, 1)
  scores <- cbind(rank = 1:7, code = 2^(0:6))
  B <- 101L
  set.seed(711)
  expected_r <- replicate(B, {
    a <- c(2, 5)[sample.int(2, 1)]
    b <- c(1, 4, 7)[sample.int(3, 2)]
    last_pair <- c(3, 6)[sample.int(2, 1)]
    as.numeric(1:7 %in% c(a, b, last_pair))
  })
  after_r <- .GlobalEnv$.Random.seed

  set.seed(711)
  expected_cpp <- replicate(B, {
    a <- c(2, 5)[sample.int(2, 1, replace = TRUE)]
    omit <- c(7, 4, 1)[sample.int(3, 1, replace = TRUE)]
    last_pair <- c(3, 6)[sample.int(2, 1, replace = TRUE)]
    as.numeric(1:7 %in% c(a, setdiff(c(1, 4, 7), omit), last_pair))
  })
  after_cpp <- .GlobalEnv$.Random.seed
  expect_false(identical(expected_r, expected_cpp))

  set.seed(711)
  expect_identical(blocked_randomization_batches(z, block, B)(), expected_r)
  expect_identical(.GlobalEnv$.Random.seed, after_r)
  set.seed(711)
  expect_identical(blocked_randomization_batches(z, block, B, sampler = "cpp")(),
                   expected_cpp)
  expect_identical(.GlobalEnv$.Random.seed, after_cpp)

  # The powers of two distinguish every assignment, even tied rank sums.
  expected <- crossprod(expected_cpp, scores)
  set.seed(711)
  expect_identical(sample_rank_sums(scores, z, B, block), expected)
  expect_identical(.GlobalEnv$.Random.seed, after_cpp)
  set.seed(711)
  expect_identical(sample_rank_sums(scores, z, B, block, sampler = "cpp"), expected)
  expect_identical(.GlobalEnv$.Random.seed, after_cpp)
})

test_that("cpp_pairs retains the joint distribution and upper-tail ties", {
  # In factor order treat two of (4,7,10), one of (3,8), one of (2,5,9)
  # and one of (1,6). The top score marks one unit per stratum.
  block <- factor(c("b", "c", "a", "d", "c", "b", "d", "a", "c", "d"),
                  levels = c("d", "a", "c", "b"))
  z <- as.numeric(1:10 %in% c(1, 7, 8, 9, 10))
  # The code sum identifies the treated set even if the other sums tie.
  scores <- cbind(code = 2^(0:9), top = as.numeric(1:10 %in% c(8, 6, 9, 10)),
                  signed = 2 * (1:10) - 11)
  choices <- expand.grid(a = c(3, 8), b = c(1, 6), omit = c(10, 7, 4),
                         single = c(2, 5, 9))
  possible <- vapply(seq_len(nrow(choices)), function(i) {
    pick <- choices[i, ]
    treated <- c(pick$a, pick$b, pick$single, setdiff(c(4, 7, 10), pick$omit))
    as.numeric(1:10 %in% treated)
  }, numeric(10))
  exact <- crossprod(possible, scores)
  observed <- sum(z * scores[, "top"])
  expect_equal(length(unique(exact[, "code"])), 36)
  expect_equal(observed, 3)
  expect_equal(sum(exact[, "top"] == observed), 9)
  expect_equal(mean(exact[, "top"] >= observed), 11 / 36)

  # Decode both pair choices before the two triples. Each of the four
  # possible low-bit patterns indexes one pair of choices in expand.grid.
  # Reusing a bit across pairs would preserve the separate treated counts.
  B <- 10000L
  set.seed(901)
  index <- replicate(B, {
    pairs <- (sample.int(2^30, 1, replace = TRUE) - 1) %% 4
    triples <- sample.int(3, 2, replace = TRUE) - 1L
    1 + pairs + 4 * triples[1] + 12 * triples[2]
  })
  after <- .GlobalEnv$.Random.seed
  expect_setequal(index, 1:36)
  expected <- possible[, index]
  expect_true(sum(colSums(expected != z) == 0) > 1)

  set.seed(901)
  draw <- blocked_randomization_batches(z, block, B, batch_size = B,
                                        sampler = "cpp_pairs")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(901)
  sums <- sample_rank_sums(scores, z, B, block, sampler = "cpp_pairs")
  expect_identical(sums, exact[index, ])
  expect_identical(.GlobalEnv$.Random.seed, after)
  # Swapping the two pair choices can leave top and signed unchanged.
  # Rotate the identifying score through the other two positions too.
  for (cols in list(c(2, 1, 3), c(3, 2, 1))) {
    set.seed(901)
    reordered <- sample_rank_sums(scores[, cols], z, B, block, sampler = "cpp_pairs")
    expect_identical(reordered, exact[index, cols])
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
  # Compare the Monte Carlo p-value on the same draws, including all ties.
  hits <- exact[index, "top"] >= observed
  expect_equal((1 + sum(sums[, "top"] >= observed)) / (B + 1),
               (1 + sum(hits)) / (B + 1), tolerance = 0)
})

test_that("each new assignment starts with fresh bits even for one pair", {
  for (p in c(1L, 29L, 30L, 31L, 60L, 61L)) {
    # The first two numeric labels look identical as text.
    block <- rep(1e15 + (seq_len(p) - 1), 2)
    z <- rep(1:0, each = p)
    set.seed(902)
    expected <- replicate(17, {
      words <- sample.int(2^30, ceiling(p / 30), replace = TRUE) - 1L
      bits <- matrix(as.integer(intToBits(words)), nrow = 32L)
      second <- bits[1:30, , drop = FALSE][seq_len(p)]
      c(1L - second, second)
    })
    after <- .GlobalEnv$.Random.seed
    set.seed(902)
    draw <- blocked_randomization_batches(z, block, 17, 8, "integer", "cpp_pairs")
    first <- draw()
    middle <- draw()
    last <- draw()
    expect_identical(dim(last), c(2L * p, 1L))
    expect_identical(cbind(first, middle, last), expected)
    expect_null(draw())
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(902)
    sums <- sample_rank_sums(seq_along(z), z, 17, block, sampler = "cpp_pairs")
    expect_identical(sums, crossprod(expected, seq_along(z)))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("31 pairs coexist with fixed and unequal treatment fractions", {
  # Interleave units. Two fixed pairs must consume no bits. A treated
  # singleton contributes its score every time. Include both sides of
  # the 56-unit cutoff and large blocks with 10% and 90% treated.
  width <- c(rep(2L, 14), 56L, 2L, 57L, 58L, 2L, 100L, 100L, 1L, rep(2L, 17))
  count <- c(rep(1L, 14), 12L, 0L, 19L, 29L, 2L, 10L, 90L, 1L, rep(1L, 17))
  position <- sequence(width)
  order_rows <- order(position, decreasing = TRUE)
  block <- rep(seq_along(width), width)[order_rows]
  z <- as.integer(position <= rep(count, width))[order_rows]
  paired <- which(width == 2L & count == 1L)
  rest <- which(!block %in% paired)
  first <- match(paired, block)
  second <- length(block) + 1L - match(paired, rev(block))

  # Replay the other blocks with the independently tested cpp sampler.
  set.seed(903)
  other <- blocked_randomization_batches(z[rest], block[rest], 41, 1, sampler = "cpp")
  expected <- matrix(0, length(z), 41)
  for (j in seq_len(41)) {
    words <- sample.int(2^30, 2, replace = TRUE) - 1
    bits <- c(floor(words[1] / 2^(0:29)) %% 2, words[2] %% 2)
    expected[first, j] <- 1 - bits
    expected[second, j] <- bits
    expected[rest, j] <- other()
    if (j == 7L) {
      after_seven <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed

  set.seed(903)
  draw <- blocked_randomization_batches(z, block, 41, 20, sampler = "cpp_pairs")
  a <- draw(7)
  expect_identical(draw(0), matrix(numeric(), length(z), 0))
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  b <- draw()
  last <- draw()
  expect_identical(dim(a), c(length(z), 7L))
  expect_identical(dim(b), c(length(z), 20L))
  expect_identical(dim(last), c(length(z), 14L))
  expect_null(draw())
  actual <- cbind(a, b, last)
  expect_identical(actual, expected)
  expect_true(all(rowsum(actual, block) == count))
  expect_identical(.GlobalEnv$.Random.seed, after)

  id <- seq_along(z)
  scores <- cbind(squared = id^2, signed = 2 * id - length(z))
  set.seed(903)
  a <- sample_rank_sums(scores, z, 7, block, sampler = "cpp_pairs")
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  b <- sample_rank_sums(scores, z, 34, block, sampler = "cpp_pairs")
  expect_identical(rbind(a, b), crossprod(expected, scores))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("without varying pairs cpp_pairs reproduces cpp draws and sums", {
  block <- rep(1:4, c(2, 3, 4, 100))
  z <- as.numeric(sequence(c(2, 3, 4, 100)) <= c(0, 2, 1, 90)[block])
  set.seed(904)
  expected <- blocked_randomization_batches(z, block, 33, sampler = "cpp")()
  after <- .GlobalEnv$.Random.seed
  set.seed(904)
  draw <- blocked_randomization_batches(z, block, 33, sampler = "cpp_pairs")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(904)
  sums <- sample_rank_sums(seq_along(z), z, 33, block, sampler = "cpp_pairs")
  expect_identical(sums, crossprod(expected, seq_along(z)))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("fixed pairs and empty requests use no random numbers", {
  block <- rep(1:2, 2)
  fixed <- c(1, 0, 1, 0)
  varying <- c(1, 1, 0, 0)
  set.seed(905)
  before <- .GlobalEnv$.Random.seed
  draw <- blocked_randomization_batches(fixed, block, 3, sampler = "cpp_pairs")
  expect_identical(draw(), matrix(fixed, 4, 3))
  expect_identical(sample_rank_sums(1:4, fixed, 3, block, sampler = "cpp_pairs"),
                   matrix(4, 3, 1))
  empty <- blocked_randomization_batches(varying, block, 0, sampler = "cpp_pairs")
  expect_null(empty())
  expect_identical(sample_rank_sums(1:4, varying, 0, block, sampler = "cpp_pairs"),
                   matrix(numeric(), 0, 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("both cpp_pairs calls require uniform integer draws", {
  # Callers can change R's sampling method after creating a generator.
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()[3]
  on.exit({
    suppressWarnings(RNGkind(sample.kind = kind))
    if (is.null(old)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)
  z <- c(1, 1, 0, 0)
  block <- rep(1:2, 2)
  set.seed(906)
  draw <- blocked_randomization_batches(z, block, 1, sampler = "cpp_pairs")
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  before <- .GlobalEnv$.Random.seed
  expect_error(draw(), "Rejection")
  expect_error(sample_rank_sums(1:4, z, 1, block, sampler = "cpp_pairs"), "Rejection")
  expect_identical(.GlobalEnv$.Random.seed, before)
  RNGkind(sample.kind = "Rejection")
  expect_identical(dim(draw()), c(4L, 1L))
  expect_null(draw())
})

test_that("the two large strata use separate choices after a pair", {
  # Reusing the ten treated positions as the ten controls in the other
  # stratum would give each the right marginal distribution. Reconstruct
  # every choice in R without calling the existing C++ sampler.
  block <- rep(1:3, c(2, 100, 100))
  z <- c(1, 0, as.numeric(1:100 <= 10), as.numeric(1:100 <= 90))
  set.seed(907)
  expected <- replicate(37, {
    second <- (sample.int(2^30, 1, replace = TRUE) - 1) %% 2
    a <- sample.int(100, 10)
    b <- sample.int(100, 90)
    c(1 - second, second, 1:100 %in% a, 1:100 %in% b)
  })
  after <- .GlobalEnv$.Random.seed
  set.seed(907)
  draw <- blocked_randomization_batches(z, block, 37, sampler = "cpp_pairs")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(907)
  sums <- sample_rank_sums(1:202, z, 37, block, sampler = "cpp_pairs")
  expect_identical(sums, crossprod(expected, 1:202))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("a misspelled or unsupported sampler cannot silently change draws", {
  z <- c(1, 0)
  block <- c(1, 1)
  # The new option applies to blocked assignments and compiled sums.
  # A single pair is still a valid blocked design.
  expect_error(complete_randomization_batches(2, 1, 1, sampler = "cpp_pairs"),
               "sampler")
  expect_error(blocked_randomization_batches(z, block, 1, sampler = "cpp_pair"),
               "sampler")
  expect_error(sample_rank_sums(1:2, z, 1, block, sampler = "cpp_pair"), "sampler")
  expect_error(sample_rank_sums(1:2, z, 0, block, sampler = "R"), "sampler")
})
