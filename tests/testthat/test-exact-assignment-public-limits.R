test_that("the default of 1,024 columns can be overridden without changing assignments", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # All choose(18, 9) = 48,620 columns would fit in a million entries.
  # With the exact default the first 1,024 are available on their own.
  z <- rep(1:0, each = 9)
  draw <- make(z)
  first <- draw()
  expect_identical(dim(first), c(18L, 1024L))
  expect_identical(first[, 1], as.double(z))
  expect_error(draw(1025))
  larger <- make(z, batch_size = 2048)
  expect_identical(larger(), cbind(first, draw()))

  # A complete pass with more than 1,024 assignments checks that the
  # default limits one request, not the number of assignments returned.
  z <- rep(1:0, c(6, 7))
  expected <- utils::combn(13, 6, function(i) { as.numeric(1:13 %in% i) })
  expect_identical(enum_collect(make(z), 1716, 1024, 13), expected)
})

test_that("the default divides a million entries by pupil rows before rounding down", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # Ten school pairs give 2^10 assignments. With 1,500 interleaved
  # pupils, 666 columns need 999,000 entries. Rounding to the nearest
  # integer would give 667 columns and 1,000,500 entries.
  school <- rep_len(1:20, 1500)
  district <- rep(1:10, each = 2)
  z <- rep(1:0, 10)
  for (storage in c("integer", "double")) {
    # At one row per school the default fits all assignments. The
    # pupil version must split those very same columns across calls.
    schools <- make(z, strata = district, storage = storage)
    expected <- schools()
    expect_identical(dim(expected), c(20L, 1024L))
    expect_null(schools())
    draw <- make(z[school], strata = district[school], clusters = school,
                 storage = storage)
    first <- draw()
    expect_identical(typeof(first), storage)
    expect_identical(first, expected[school, 1:666])
    expect_identical(draw(), expected[school, 667:1024])
    expect_null(draw())
  }
})

test_that("a column longer than a million entries still fits on its own", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # One school or the other is treated. A zero default would never
  # return either assignment. Two columns would exceed the entry target.
  school <- rep_len(1:2, 1000001)
  draw <- make(school == 1L, clusters = school, storage = "integer")
  expect_identical(dim(draw()), c(1000001L, 1L))
  expect_identical(dim(draw()), c(1000001L, 1L))
  expect_null(draw())
})

test_that("a smaller batch saves space but leaves the full amount of work unchanged", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # Four assignments of six pupils require 24 labels in total. With
  # three columns the returned matrix contains 18 labels at a time.
  school <- c(1, 1, 2, 3, 4, 4)
  district <- rep(1:2, each = 3)
  z <- c(0, 0, 1, 0, 1, 1)
  for (storage in c("integer", "double")) {
    bytes <- if (storage == "integer") { 4 } else { 8 }
    create <- function(width, count = 4, labels = 24, space = 18 * bytes) {
      make(z, strata = district, clusters = school, storage = storage,
           batch_size = width, max_assignments = count, max_labels = labels,
           max_batch_bytes = space)
    }
    expected <- enum_collect(create(3), 4, 3, 6)
    expect_identical(typeof(expected), storage)
    expect_error(create(3, space = 18 * bytes - 1), "max_batch_bytes")
    expect_error(create(4), "max_batch_bytes")
    expect_identical(enum_collect(create(1), 4, 1, 6), expected)
    expect_error(create(1, count = 3), "max_assignments")
    expect_error(create(1, labels = 23), "max_labels")
    # Only four columns exist, even with a much larger request.
    expect_identical(create(100, space = 24 * bytes)(), expected)
  }
})

test_that("the default work limits count whole assignments and original rows", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # Five districts with two treated schools out of five give 10^5
  # assignments. At 500 pupils we reach both limits simultaneously.
  district <- rep(1:5, each = 5)
  treated <- rep(c(1, 1, 0, 0, 0), 5)
  create <- function(n, ...) {
    id <- rep_len(1:25, n)
    make(treated[id], clusters = id, strata = district[id], batch_size = 1, ...)
  }
  expect_identical(dim(create(500)()), c(500L, 1L))
  expect_error(create(501), "max_labels")
  expect_identical(dim(create(501, max_labels = 50100000)()), c(501L, 1L))

  # With 20 people and 10 treated, choose(20, 10) = 184,756.
  z <- rep(1:0, each = 10)
  expect_error(make(z, batch_size = 1), "max_assignments")
  draw <- make(z, batch_size = 1, max_assignments = 184756)
  expect_identical(draw(), matrix(as.double(z)))
})

test_that("the default 64 MiB limit applies to matrix entries", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # Ten school pairs give 1,024 columns. At 8,192 pupils the double
  # matrix requires exactly 8192 * 1024 * 8 bytes. Check construction
  # only so the test never needs to allocate this matrix.
  create <- function(n, storage) {
    id <- rep_len(1:20, n)
    make(rep(1:0, 10)[id], strata = rep(1:10, each = 2)[id], clusters = id,
         batch_size = 1024, storage = storage)
  }
  expect_true(is.function(create(8192, "double")))
  expect_error(create(8193, "double"), "max_batch_bytes")
  expect_true(is.function(create(8193, "integer")))
})
