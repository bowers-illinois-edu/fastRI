test_that("exact batches are public but the choice of algorithm is private", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  # The dots separate treatment from arguments that must be named.
  expect_identical(names(formals(make)),
                   c("treatment", "...", "strata", "clusters", "batch_size",
                     "storage", "max_assignments", "max_labels", "max_batch_bytes"))
  expect_true(is.function(make(treatment = c(1, 0))))
  expect_error(make(c(1, 0), method = "lists"))
  expect_error(make(c(1, 0), nperm = 1))
  expect_error(make(c(1, 0), batch = 1))
  expect_error(make(c(1, 0), unused = NULL))
})

test_that("naming schools as clusters or blocks describes different experiments", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  school <- c("A", "A", "B", "C", "D", "D")
  district <- c(1, 1, 1, 2, 2, 2)
  z <- c(0, 0, 1, 0, 1, 1)

  # These are valid labels in either role. An unnamed school vector
  # could silently fix every pupil's observed treatment.
  expect_error(make(z, school))
  expect_error(make(z, district, clusters = school))
  expect_error(make(z, strata = district, school))
  expect_error(make(z, cluster = school))
  expect_error(make(z, strata = district, clusters = school, 3))

  fixed <- make(z, strata = school)
  expect_identical(fixed(), matrix(z))
  expect_null(fixed())

  # One school per district. A and B alternate while C stays treated,
  # then they alternate again with D. Only the last column matches z.
  by_district <- make(z, strata = district, clusters = school, batch_size = 3)
  first <- by_district()
  last <- by_district()
  expect_identical(first, cbind(c(1, 1, 0, 1, 0, 0),
                                c(0, 0, 1, 1, 0, 0),
                                c(1, 1, 0, 0, 1, 1)))
  expect_identical(last, matrix(z))
  expect_null(by_district())

  # Without districts all six school pairs are possible. The same
  # treatment vector permits 20 assignments if we randomize pupils.
  whole <- make(z, clusters = school)
  pairs <- treated_columns(LETTERS[1:4], c("AB", "AC", "AD", "BC", "BD", "CD"))
  expect_identical(whole(), pairs[c(1, 1, 2, 3, 4, 4), ])
  expect_null(whole())
  pupils <- make(z)
  expect_identical(enum_sorted(pupils()), enum_sorted(enum_reference(z)))
  expect_null(pupils())
})

test_that("a short last batch has the same weight per assignment as the first", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  school <- c("A", "A", "B", "C", "D", "D")
  district <- c(1, 1, 1, 2, 2, 2)
  z <- c(0, 0, 1, 0, 1, 1)
  # Use the number of treated pupils as a balance statistic. AC, BC,
  # AD and BD give 3, 2, 4 and 3. Both ties count. With width three
  # the separate upper tails are 2/3 and 1, whose mean would be 5/6.
  for (width in c(1, 3, 4)) {
    draw <- make(z, clusters = school, strata = district, batch_size = width)
    hits <- total <- 0
    for (i in seq_len(ceiling(4 / width))) {
      Z <- draw()
      hits <- hits + sum(colSums(Z) >= sum(z))
      total <- total + ncol(Z)
    }
    expect_null(draw())
    expect_equal(total, 4)
    expect_equal(hits / total, 3/4)
  }
})

test_that("complete assignments keep CMRSS columns through uneven requests", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  set.seed(824)
  before <- .GlobalEnv$.Random.seed
  # Treat three of five. ACE is fifth, even when the input is logical.
  z <- c(TRUE, FALSE, TRUE, FALSE, TRUE)
  expected <- five_triples()
  for (storage in c("double", "integer")) {
    storage.mode(expected) <- storage
    draw <- make(z, batch_size = 4, storage = storage)
    other <- make(z, batch_size = 10, storage = storage)
    empty <- expected[, FALSE, drop = FALSE]
    expect_identical(draw(0), empty)
    expect_identical(draw(k = 1), expected[, 1, drop = FALSE])
    for (bad in list(-1, 1.5, 5, NA_real_, Inf, c(1, 2))) {
      expect_error(draw(bad))
    }
    expect_identical(other(), expected)
    expect_null(other())
    expect_identical(draw(), expected[, 2:5])
    expect_identical(draw(0), empty)
    expect_identical(draw(4), expected[, 6:9])
    expect_identical(draw(), expected[, 10, drop = FALSE])
    expect_null(draw())
    expect_identical(draw(0), empty)
    expect_null(draw(1))
    restart <- make(z, batch_size = 3, storage = storage)
    expect_identical(enum_collect(restart, 10, 3, 5), expected)
  }
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("blocking alone keeps both pairs even with an explicit NA level", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  block <- addNA(factor(c("A", "A", NA, NA)))
  z <- c(1, 0, 0, 1)
  expected <- treated_columns(LETTERS[1:4], c("AC", "BC", "AD", "BD"))
  draw <- make(z, strata = block, batch_size = 2)
  expect_identical(enum_collect(draw, 4, 2, 4), expected)
  is.na(block)[4] <- TRUE
  expect_error(make(z, strata = block), "missing")
})

test_that("invalid inputs fail before the first request", {
  make <- getExportedValue("fastRI", "exact_assignment_batches")
  z <- c(1, 1, 0, 0)
  expect_true(is.function(make(z)))
  expect_error(make(numeric()), "treatment")
  expect_error(make(c(1, NA)), "treatment")
  expect_error(make(c(1, 2)), "treatment")
  expect_error(make(z, clusters = c(1, 1, 1, 2)), "treatment")
  expect_error(make(z, clusters = c(1, 1, 2, 2), strata = 1:4), "block|strata")
  expect_error(make(z, clusters = c(1, 1, 2, NA)), "missing")
  expect_error(make(z, strata = 1:3), "block|strata")
  expect_error(make(z, storage = "raw"), "storage")
  for (bad in list(0, 1.5, Inf, NA_real_)) {
    expect_error(make(z, batch_size = bad), "batch_size")
  }
})
