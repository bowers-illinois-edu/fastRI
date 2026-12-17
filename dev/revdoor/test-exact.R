# Run from fastperm in a new R session. Only the two local checkouts
# participate in the reference checks. No timing belongs in this file.
library(testthat)
pkgload::load_all("../RIQITE", export_all = FALSE, helpers = FALSE)
pkgload::load_all("../CMRSS_jake", export_all = FALSE, helpers = FALSE)
reference_only <- "--reference-only" %in% commandArgs(trailingOnly = TRUE)

methods_for_test <- function(s) {
  list(list(name = "Wilcoxon", scale = FALSE),
       list(name = "Stephenson", s = s, scale = FALSE))
}

# For small n we can list every binary vector, then keep the ones with
# exactly m ones. This uses neither package's generator nor revdoor.
exact_reference <- function(z, y, s) {
  n <- length(z)
  m <- sum(z)
  labels <- as.matrix(expand.grid(rep(list(0:1), n)))
  labels <- labels[rowSums(labels) == m, , drop = FALSE]
  stopifnot(nrow(labels) == choose(n, m), !anyDuplicated(y))
  r <- rank(y)
  sums <- cbind(drop(labels %*% r), drop(labels %*% choose(r - 1, s - 1)))
  observed <- which(drop(labels %*% z) == m)

  # With tied sums, the last rank in descending order includes every tie.
  # CMRSS compares the smallest share on each assignment to the observed
  # minimum. Both sums must refer to the same assignment at this step.
  shares <- apply(sums, 2, function(x) {
    rank(-x, ties.method = "max") / length(x)
  })
  minima <- pmin(shares[, 1], shares[, 2])

  # With fewer treated units RIQITE by default tests the controls on -Y.
  # For Stephenson scores we cannot replace this by scoring treated units
  # on Y. We recompute the entire distribution for the reversed labels.
  riqite <- shares[observed, 2]
  if (m < n / 2) {
    reversed <- drop((1 - labels) %*% choose(rank(-y) - 1, s - 1))
    riqite <- mean(reversed >= reversed[observed])
  }
  list(sums = sums, minima = minima, riqite = riqite,
       cmrss = mean(minima <= minima[observed]))
}

test_that("ties in one rank sum need not be ties in the other", {
  ref <- exact_reference(c(1, 0, 0, 1), 1:4, 3)
  # For pairs 12, 13, 14, 23, 24, 34, the sums are (3,0), (4,1),
  # (5,3), (5,1), (6,3), (7,4). We observed pair 14.
  expect_equal(sort(ref$minima), (1:6) / 6)
  expect_equal(ref$riqite, 3 / 6)
  expect_equal(ref$cmrss, 3 / 6)
})

# Allow a different order of assignments, but keep each pair of sums
# together. Sorting the two columns separately would hide misalignment.
joint_sums <- function(w, stephenson) {
  sort(paste(w, stephenson, sep = "/"))
}

check_exact <- function(z, y, s) {
  n <- length(z)
  m <- sum(z)
  methods <- methods_for_test(s)
  ref <- exact_reference(z, y, s)
  pairs <- joint_sums(ref$sums[, 1], ref$sums[, 2])
  expect_equal(RIQITE::pval_quantile(z, y, n, 0, method.list = methods[[2]],
                                     nperm = Inf), ref$riqite, tolerance = 0)
  expect_equal(CMRSS::comb_p_val_cre(z, y, n, 0, methods, nperm = Inf),
               ref$cmrss, tolerance = 0)
  native <- CMRSS:::null_stats_cre(n, m, methods, nperm = Inf)
  expect_identical(joint_sums(format(native[[1]]$stats), format(native[[2]]$stats)),
                   pairs)
  if (!reference_only) {
    scores <- lapply(methods, function(method) { RIQITE::whole_scores(n, method) })
    sums <- revdoor_sums(n, m, scores)
    expect_true(all(vapply(sums, RIQITE::is_whole, logical(1))))
    expect_identical(joint_sums(format(sums[[1]]), format(sums[[2]])), pairs)
    expect_equal(revdoor_riqite(z, y, methods[[2]]), ref$riqite, tolerance = 0)
    expect_equal(revdoor_cmrss(z, y, methods), ref$cmrss, tolerance = 0)
  }
}

if (!reference_only) {
  source("dev/revdoor/exact.R")
}

test_that("the full tests agree with enumeration for every observed pair", {
  for (pair in combn(4, 2, simplify = FALSE)) {
    check_exact(as.numeric(1:4 %in% pair), 1:4, 3)
  }
})

test_that("the exact upper tail at the unique maximum is 1/20", {
  z <- c(0, 0, 0, 1, 1, 1)
  ref <- exact_reference(z, 1:6, 3)
  expect_equal(ref$riqite, 1 / 20)
  expect_equal(ref$cmrss, 1 / 20)
  check_exact(z, 1:6, 3)
})

test_that("unequal arms and unsorted outcomes preserve each package's test", {
  z <- c(1, 0, 0, 0, 1, 0)
  y <- c(1, 4, 6, 3, 5, 2)
  # We treated ranks 1 and 5. On -Y they have ranks 6 and 2 with scores
  # 10 and 0. Of 15 pairs only (3,6), (4,6) and (5,6) exceed 10.
  # The other 12 give control sums at least as large as observed.
  expect_equal(exact_reference(z, y, 3)$riqite, 12 / 15)
  check_exact(z, y, 3)
  check_exact(1 - z, y, 3)
  check_exact(rep(c(0, 1), 6), 12:1, 10)
})

test_that("a one-unit difference above 2^53 survives every exchange", {
  # If we round the third and fourth scores to the same double, the
  # upper tail at 2^53 + 2 changes from 2/6 to 1/6.
  scores <- RIQITE::as_whole(c("0", "1", "9007199254740992", "9007199254740993"))
  wanted <- c("1", "9007199254740992", "9007199254740993",
              "9007199254740993", "9007199254740994", "18014398509481985")
  native <- RIQITE::whole_sums(RIQITE::assign_CRE(4, 2, Inf), scores)
  threshold <- RIQITE::as_whole("9007199254740994")
  expect_identical(sort(format(native)), sort(wanted))
  expect_equal(mean(RIQITE::whole_compare(native, threshold) >= 0), 2 / 6)
  if (!reference_only) {
    sums <- revdoor_sums(4, 2, list(scores))[[1]]
    expect_true(RIQITE::is_whole(sums))
    expect_identical(sort(format(sums)), sort(wanted))
    expect_equal(mean(RIQITE::whole_compare(sums, threshold) >= 0), 2 / 6)
  }
})

test_that("CMRSS preserves the combined tail with large Stephenson scores", {
  # CMRSS tests/testthat/test-whole-number-cre.R verifies this fraction
  # independently with gmp. Here we use Wilcoxon in place of Stephenson
  # s = 2. This adds one per treated unit to every first score sum.
  y <- 1:100
  z <- as.numeric(y %in% c(31, 100))
  methods <- methods_for_test(30)
  expect_equal(CMRSS::comb_p_val_cre(z, y, 100, 0, methods, nperm = Inf),
               118 / 4950, tolerance = 0)
  if (!reference_only) {
    expect_equal(revdoor_cmrss(z, y, methods), 118 / 4950, tolerance = 0)
  }
})
