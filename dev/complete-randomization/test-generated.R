# The two downstream packages draw uniform subsets independently. Check
# their current seeded results before asking fastRI to reproduce them.
# Only these small reference comparisons need the full assignment matrix.
test_that("the same seed reproduces the existing complete randomizations", {
  set.seed(17)
  cmrss <- CMRSS::assign_CRE(n = 9, m = 4, nperm = 11)
  set.seed(17)
  riqite <- RIQITE::assign_CRE(n = 9, m = 4, nperm = 11)
  expect_identical(cmrss, riqite)
})

test_that("fastRI supplies the assignments CMRSS and RIQITE would draw", {
  set.seed(17)
  cmrss <- CMRSS::assign_CRE(n = 9, m = 4, nperm = 11)
  set.seed(17)
  riqite <- RIQITE::assign_CRE(n = 9, m = 4, nperm = 11)

  for (size in c(1L, 5L, 11L)) {
    set.seed(17)
    next_batch <- fastRI:::complete_randomization_batches(
      n = 9, m = 4, nperm = 11, batch_size = size
    )
    for (first in seq.int(1L, 11L, by = size)) {
      last <- min(first + size - 1L, 11L)
      batch <- next_batch()
      expect_equal(batch, cmrss[, first:last, drop = FALSE])
      expect_equal(batch, riqite[, first:last, drop = FALSE])
    }
    expect_null(next_batch())
  }
})
