# Identical columns alone cannot tell us which method fastRI chose.
# Check the recorded choices for both methods at construction, after
# a short request and again after the short final batch.
for (enum_method in c("lists", "hybrid")) {
  test_that(paste(enum_method, "uses the configured width to select a method per block"), {
    z <- c(1, 1, 0, 0, 1, 1, 1, 0, 0)
    b <- rep(1:2, c(4, 5))
    # Choose two of four and three of five. The thresholds are 6 and 10.
    for (width in c(5, 6, 7, 9, 10, 11)) {
      draw <- order_draw(enum_method, z, width, strata = b)
      expected <- c("lists", "lists")
      if (enum_method == "hybrid" && width < 6) {
        expected <- c("counts", "counts")
      }
      if (enum_method == "hybrid" && width >= 6 && width < 10) {
        expected <- c("lists", "counts")
      }
      expect_identical(order_choices(draw), expected)
      expect_equal(ncol(draw(1)), 1)
      expect_identical(order_choices(draw), expected)
      enum_collect(draw, 59, width, 9)
      expect_identical(order_choices(draw), expected)
    }
  })
}

for (enum_method in c("reviewed", "lists", "hybrid")) {
  test_that(paste(enum_method, "keeps the ten-choice block first when the other has six"), {
    # With a width of seven, only the second block fits in a list
    # under the hybrid rule. Grouping blocks by method would put
    # different people in column 2.
    pairs <- treated_columns(LETTERS[1:4], c("AB", "AC", "AD", "BC", "BD", "CD"))
    expected <- rbind(five_triples()[, rep(1:10, 6)], pairs[, rep(1:6, each = 10)])
    draw <- order_draw(enum_method, expected[, 14], 7, strata = rep(1:2, c(5, 4)))
    expect_identical(draw(1), expected[, 1, drop = FALSE])
    if (enum_method == "hybrid") {
      expect_identical(order_choices(draw), c("counts", "lists"))
    }
    expect_identical(enum_collect(draw, 59, 7, 9), expected[, 2:60])
  })

  test_that(paste(enum_method, "keeps independent positions through uneven requests"), {
    set.seed(823)
    before <- .GlobalEnv$.Random.seed
    for (storage in c("integer", "double")) {
      expected <- five_triples()
      storage.mode(expected) <- storage
      z <- expected[, 6]
      draw <- order_draw(enum_method, z, 4, storage = storage)
      other <- order_draw(enum_method, z, 4, storage = storage)
      empty <- expected[, FALSE, drop = FALSE]
      expect_identical(draw(0), empty)
      expect_identical(draw(3), expected[, 1:3])
      expect_identical(other(), expected[, 1:4])
      expect_error(draw(5), "request|batch_size")
      expect_error(draw(1.5), "request|batch_size")
      expect_identical(draw(0), empty)
      expect_identical(draw(1), expected[, 4, drop = FALSE])
      expect_identical(draw(), expected[, 5:8])
      expect_identical(draw(), expected[, 9:10])
      expect_null(draw(1))
      expect_identical(draw(0), empty)
      expect_null(draw())
      expect_identical(other(), expected[, 5:8])
      expect_identical(other(2), expected[, 9:10])
      expect_null(other())
      restart <- order_draw(enum_method, z, 4, storage = storage)
      expect_identical(restart(), expected[, 1:4])
    }
    expect_identical(.GlobalEnv$.Random.seed, before)
  })

  test_that(paste(enum_method, "returns fixed designs once and rejects missing codes"), {
    for (z in list(0, 1, c(0, 0, 1, 1))) {
      draw <- order_draw(enum_method, z, 2, strata = z)
      expect_identical(draw(), matrix(z))
      expect_null(draw())
    }
    # Both clusters have consistent treatment. Only a missing code
    # should make these labels invalid.
    z <- c(1, 1, 0, 0)
    b <- addNA(factor(c("A", "A", NA, NA)))
    expect_identical(order_draw(enum_method, z, 2, strata = b)(), matrix(z))
    schools <- order_draw(enum_method, z, 2, clusters = b)
    expect_identical(schools(), matrix(c(z, 1 - z), nrow = 4))
    is.na(b)[4] <- TRUE
    expect_error(order_draw(enum_method, z, 2, strata = b), "missing")
    expect_error(order_draw(enum_method, z, 2, clusters = b), "missing")
  })

  test_that(paste(enum_method, "checks all three limits before the first batch"), {
    # Six school pairs, seven pupils, four columns per batch. Charge
    # for 42 pupil labels in all and up to 28 entries at a time.
    id <- c(1:4, 2, 3, 2)
    z <- c(1, 0, 0, 1)[id]
    for (storage in c("integer", "double")) {
      bytes <- if (storage == "integer") { 28 * 4 } else { 28 * 8 }
      make <- function(count = 6, work = 42, space = bytes) {
        order_draw(enum_method, z, 4, clusters = id, storage = storage,
                   max_assignments = count, max_labels = work, max_batch_bytes = space)
      }
      actual <- enum_collect(make(), 6, 4, 7)
      expect_identical(typeof(actual), storage)
      expect_error(make(count = 5), "exceed.*max_assignments")
      expect_error(make(work = 41), "exceed.*max_labels")
      expect_error(make(space = bytes - 1), "exceed.*max_batch_bytes")
    }
    # Refuse a large block and a product of 64 pairs before trying
    # to list the subsets or allocating a matrix of all assignments.
    for (b in list(NULL, rep(1:64, each = 2))) {
      expect_error(order_draw(enum_method, rep(1:0, 64), 1, strata = b),
                   "exceed.*max_assignments")
    }
  })

  test_that(paste(enum_method, "retains treated order above the default work limit"), {
    # 20 choose 10 exceeds 100,000. If the caller raises the limit,
    # the reviewed traversal can supply these columns without a table.
    z <- rep(c(1, 0), each = 10)
    draw <- order_draw(enum_method, z, 3, max_assignments = 184756)
    if (enum_method != "reviewed") {
      expect_identical(order_choices(draw), "reviewed")
    }
    expected <- vapply(10:12, function(last) {
      as.numeric(1:20 %in% c(1:9, last))
    }, numeric(20))
    expect_identical(draw(), expected)
  })
}
