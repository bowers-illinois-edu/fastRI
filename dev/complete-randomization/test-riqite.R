check_riqite <- function(assignments, batches, z, method) {
  n <- length(z)
  m <- sum(z)
  y <- seq_len(n) + 0.005 * z
  sums <- function(batch) {
    RIQITE::null_dist(n, m, method.list = method, Z.perm = batch)
  }
  pooled <- do.call(c, lapply(batches, sums))
  expect_same_sums(pooled, sums(assignments))

  # Supply assignments in the original treatment labels. With fewer than
  # half treated, RIQITE reverses those labels or transforms the pooled sums.
  results <- function(Z.perm = NULL, stat.null = NULL) {
    p <- RIQITE::pval_quantile(z, y, n, 0, method.list = method,
                               Z.perm = Z.perm, stat.null = stat.null)
    ci <- RIQITE::ci_quantile(z, y, method.list = method, alpha = 0.4,
                              Z.perm = Z.perm, stat.null = stat.null)
    list(p = p, lower = ci$lower, upper = ci$upper)
  }
  full <- results(Z.perm = assignments)
  # After switching, the largest Stephenson sum occurs twice among
  # four assignments. At alpha = 0.4 even 2/4 cannot reject.
  if (m == 1 && method$name == "Stephenson") {
    expect_equal(full$lower, rep(-Inf, n))
  } else {
    expect_true(any(is.finite(full$lower)))
  }
  expect_identical(results(stat.null = pooled), full)
  full$p
}

test_that("RIQITE counts both ties even when they fall in separate batches", {
  batches <- list(pairs[, 1:3], pairs[, 4:6])
  expect_equal(check_riqite(pairs, batches, pairs[, 3], wilcoxon), 4 / 6)
})

check_switch <- function(batches) {
  single <- diag(4)
  for (method in list(wilcoxon, stephenson)) {
    check_riqite(single, batches, single[, 4], method)
  }
}

test_that("RIQITE reverses labels consistently when only one unit is treated", {
  single <- diag(4)
  check_switch(list(single[, 1:3], single[, 4, drop = FALSE]))
})

test_that("RIQITE reproduces p-values and limits from fastRI batches", {
  for (size in c(1L, 3L, 5L)) {
    p <- check_riqite(pairs, replay(pairs, size), pairs[, 3], wilcoxon)
    expect_equal(p, 4 / 6)
  }
  check_switch(replay(diag(4), 3L))
})

test_that("large Stephenson sums one unit apart remain distinct", {
  # At s = 30, ranks 29 and 30 contribute 0 and 1. Both pairs also
  # contain rank 100, whose score choose(99, 29) exceeds 2^53.
  assignments <- cbind(as.numeric(1:100 %in% c(29, 100)),
                       as.numeric(1:100 %in% c(30, 100)))
  sums <- function(batch) {
    RIQITE::null_dist(100, 2, list(name = "Stephenson", s = 30), Z.perm = batch)
  }
  full <- sums(assignments)
  expect_true(RIQITE::whole_compare(full[2], full[1]) > 0)
  expect_same_sums(do.call(c, lapply(replay(assignments, 1L), sums)), full)
})
