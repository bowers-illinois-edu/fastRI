# Run with the release candidate, CMRSS 0.3.1, RIQITE 1.0.2,
# testthat >= 3.2.0 and highs installed. The fixture comes from
# CMRSS_jake/memos/fastRI-blocked-sampler/test-fastRI-blocks.R.
# We change no CMRSS files or installed defaults. Only the draw
# supplier is replaced during the test of the public call.
library(testthat)
library(fastRI)
library(CMRSS)
stopifnot(requireNamespace("highs", quietly = TRUE))
print(sapply(c("fastRI", "CMRSS", "RIQITE", "highs"), function(pkg) {
  as.character(packageVersion(pkg))
}))

test_that("CMRSS preserves the null statistics, both tests and limits on the same draws", {
  b <- factor(c("p", "q", "b", "a", "p", "q", "b", "a", "b", "a", "a"),
              levels = c("a", "b", "q", "p"))
  z <- as.numeric(1:11 %in% c(5, 6, 9, 10, 11))
  y <- c(1, 8, 2, 3, 9, 4, 5, 6, 10, 7, 11)
  methods <- CMRSS:::polynomial_methods(c(2, 3), c(4, 3, 2, 2))
  B <- 10000L
  arms <- list(z, 1 - z, z, 1 - z)
  # Use independent draws for the test and limits in each arm.
  set.seed(824)
  supplied <- lapply(arms, function(arm) {
    draw <- blocked_randomization_batches(arm, b, B, B, "integer", "cpp_pairs")
    draw()
  })
  after <- .GlobalEnv$.Random.seed
  reference <- CMRSS:::com_null_dist_block
  nulls <- lapply(seq_along(arms), function(i) {
    arm <- arms[[i]]
    weights <- CMRSS::summary_block(arm, b)$mb
    reference(arm, b, methods, weight = weights, Z.perm = supplied[[i]])
  })
  expect_false(identical(nulls[[1]], nulls[[3]]))
  expect_false(identical(nulls[[2]], nulls[[4]]))
  side <- function(i, outcome) {
    p <- pval_comb_block(arms[[i]], outcome, k = sum(arms[[i]]), c = 0,
                         block = b, methods.list.all = methods, stat.null = nulls[[i]],
                         opt.method = "ILP_highs", statistic = FALSE)
    limits <- com_block_conf_quant_larger(
      arms[[i]], outcome, b, set = "treat", methods.list.all = methods,
      Z.perm = supplied[[i + 2L]], alpha = 0.05, tol = 0.01, opt.method = "ILP_highs"
    )
    expect_length(limits, sum(arms[[i]]))
    expect_false(anyNA(limits))
    list(p = p, lower = limits)
  }
  tr <- side(1, y)
  co <- side(2, -y)
  expected <- min(1, 2 * min(tr$p, co$p))
  expect_true(expected > 0 && expected < 1)
  expect_true(any(is.finite(tr$lower)) && any(is.finite(co$lower)))
  expect_identical(.GlobalEnv$.Random.seed, after)

  # Replay the four sets through the ordinary scoring loops. Compare
  # ordered columns as well as p-values, including a one-column batch.
  i <- 0L
  next_batch <- NULL
  widths <- integer()
  supply <- function(units.block, mb, n, size, ...) {
    batch <- next_batch(size)
    cols <- sum(widths) + seq_len(size)
    expect_identical(batch, supplied[[i]][, cols, drop = FALSE])
    widths <<- c(widths, ncol(batch))
    expect_equal(nrow(batch), n)
    for (j in seq_along(units.block)) {
      expect_true(all(colSums(batch[units.block[[j]], , drop = FALSE]) == mb[j]))
    }
    batch
  }
  score <- function(...) {
    i <<- i + 1L
    next_batch <<- blocked_randomization_batches(arms[[i]], b, B, 3333L,
                                                  "integer", "cpp_pairs")
    widths <<- integer()
    values <- reference(..., chunk_size = 3333L)
    expect_identical(widths, c(3333L, 3333L, 3333L, 1L))
    expect_null(next_batch())
    expect_equal(values, nulls[[i]], tolerance = 1e-12)
    values
  }
  pvalues <- numeric()
  original <- CMRSS::pval_comb_block
  test_arm <- function(...) {
    p <- original(...)
    pvalues <<- c(pvalues, p)
    p
  }
  local_mocked_bindings(.generate_Z_chunk_block = supply,
                        com_null_dist_block = score,
                        pval_comb_block = test_arm, .package = "CMRSS")
  set.seed(824)
  fit <- cmrss(y ~ z | b, data = data.frame(y, z, b), quantile = 1,
               c = 0, set = "all", scores = "polynomial", s = c(2, 3),
               alpha = 0.1, tol = 0.01, nperm = B, opt.method = "ILP_highs")
  expect_identical(i, 4L)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_equal(pvalues, c(tr$p, co$p), tolerance = 0)
  expect_identical(fit$test$p.value, expected)
  expect_identical(fit$bounds$k, seq_along(z))
  expect_identical(fit$bounds$lower, sort(c(tr$lower, co$lower)))
  print(c(treated = tr$p, control = co$p, combined = expected))
  print(fit$bounds$lower)
})
