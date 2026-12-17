# From fastperm, run Rscript --vanilla dev/revdoor/test-shared.R.
# The callers know the base of their digits. fastRI sees only columns
# of whole numbers. Keep these checks outside the installed package.
library(testthat)
for (path in c("../RIQITE", "../CMRSS_jake", ".")) {
  pkgload::load_all(path, export_all = FALSE, helpers = FALSE)
}

test_that("RIQITE gets the switched upper tail when two of six are treated", {
  z <- c(1, 0, 0, 0, 1, 0)
  y <- c(1, 4, 6, 3, 5, 2)
  method <- list(name = "Stephenson", s = 3)
  scores <- RIQITE::whole_scores(6, method)
  parts <- fastRI::exact_rank_sums(unclass(scores), m = 2)
  sums <- RIQITE:::new_whole(RIQITE:::whole_carry(parts))
  # In test-exact.R we show why switching only the labels gives 8/15.
  p <- RIQITE::pval_quantile(z, y, 6, 0, method.list = method,
                             score = scores, stat.null = sums, nperm = Inf)
  expect_equal(p, 12 / 15, tolerance = 0)
})

test_that("CMRSS calibrates the combined test with all score parts paired", {
  y <- 1:100
  z <- as.numeric(y %in% c(31, 100))
  methods <- list(list(name = "Wilcoxon", scale = FALSE),
                  list(name = "Stephenson", s = 30, scale = FALSE))
  scores <- lapply(methods, function(method) {
    CMRSS:::whole_rank_score(100, method)
  })
  # One call keeps the same assignment on each row across both scores.
  digits <- do.call(cbind, lapply(scores, unclass))
  sums <- fastRI::exact_rank_sums(digits, m = 2)
  columns <- rep(seq_along(scores), vapply(scores, ncol, integer(1)))
  null <- lapply(seq_along(scores), function(j) {
    parts <- sums[, columns == j, drop = FALSE]
    stats <- RIQITE:::new_whole(RIQITE:::whole_carry(parts))
    CMRSS:::whole_null(stats, scores[[j]])
  })
  p <- CMRSS::comb_p_val_cre(z, y, 100, 0, methods, stat.null.mult = null,
                             nperm = Inf)
  # CMRSS independently verifies this example with gmp.
  expect_equal(p, 118 / 4950, tolerance = 0)
})
