# Run outside package checks with randomizr and fastRI installed.
library(testthat)
library(fastRI)
library(randomizr)
source("methods.R")
test_that("every method draws the intended cluster design for 1,000 pupils", {
  for (blocked in c(FALSE, TRUE)) {
    d <- schools(blocked)
    expect_equal(length(d$id), 1000)
    expect_identical(unique(d$id), 1:100)
    expect_equal(tabulate(d$id), rep(6:14, length.out = 100) + c(rep(0, 99), 4))
    target <- if (blocked) { c(2, 4, 6, 8, 10) } else { 30 }
    strata <- if (blocked) { rep(1:5, each = 20) } else { rep(1, 100) }
    expect_equal(as.vector(rowsum(matrix(d$z[1:100]), strata)), target)
    for (B in c(1000L, 10000L)) {
      for (method in c("randomizr", "collapsed", "fastRI")) {
        set.seed(939)
        G <- assignments(d, method, B)
        expect_type(G, "integer")
        expect_identical(dim(G), c(1000L, B))
        expect_true(all(G %in% 0:1))
        schools_only <- G[1:100, ]
        expect_identical(unname(G), unname(schools_only[d$id, ]))
        expect_true(all(rowsum(schools_only, strata) == target))
        expect_gt(length(unique(colSums(G))), 1L)
        # At least seven standard deviations even for a school with p=1/2.
        expect_lt(max(abs(rowMeans(schools_only) - target[strata] /
                            tabulate(strata)[strata])), 0.12)
        if (blocked) {
          # Independent orderings in districts 4 and 5 give (8/20)*(10/20).
          # Reusing the same ordering in both would give 8/20 instead.
          both <- mean(schools_only[61, ] * schools_only[81, ])
          expect_lt(abs(both - 0.20), 0.09)
        }
        # Independent draws may repeat. Guard against recycling a few columns.
        expect_gt(ncol(unique(schools_only, MARGIN = 2)), 0.98 * B)
      }
    }
  }
})
