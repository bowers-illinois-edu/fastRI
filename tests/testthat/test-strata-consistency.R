test_that("both inclusive tails equal one when every assignment gives the same sum", {
  # We treat one member of each interleaved pair. Merging the pairs
  # would allow sums of 0 and 2 as well as 1.
  pair <- c(1L, 2L, 1L, 2L)
  z <- c(1, 0, 0, 1)
  score <- c(0, 1, 0, 1)
  for (ids in list(pair, 1e15 + (pair - 1L))) {
    cg <- fastperm_linear_cgf(score, z, ids)
    expect_equal(c(cg$supmin, cg$mean, cg$supmax), c(1, 1, 1))
    expect_equal(cg$variance, 0)
    for (side in c("greater", "less")) {
      expect_equal(fastperm_spa_linear(score, z, ids, side)$p.value, 1)
    }

    # The second sum varies independently across the two pairs.
    # Each contributes variance 1/4. The first sum cannot covary with it.
    joint <- fastperm_linear_cgf_mv(cbind(score, c(0, 0, 1, 1)), z, ids)
    expect_equal(unname(joint$mean), c(1, 1))
    expect_equal(unname(joint$cov), diag(c(0, 1 / 2)))
  }
})

test_that("samplers and exact moments agree on the design for whole clusters", {
  # Each row represents a school. We randomize schools within districts.
  # Districts 1, 2 and 3 treat 1/2, 1/3 and 2/3 of their schools.
  # Both schools in district 4 receive treatment. Districts 5 and 6
  # have one school each. Only the school in district 6 receives treatment.
  district <- c(1L, 2L, 3L, 1L, 2L, 3L, 2L, 3L, 4L, 4L, 5L, 6L)
  scores <- cbind(pupils = c(8, 6, 9, 5, 4, 3, 7, 5, 8, 9, 6, 9),
                  passed = c(3, 5, 7, 4, 2, 1, 6, 2, 6, 5, 4, 8))

  # List all 2 * 3 * 3 equally likely assignments by row number.
  # Using split() on the numeric IDs here could repeat the same error
  # we want to detect in the package.
  choices <- expand.grid(first = c(1, 4), second = c(2, 5, 7),
                         third_control = c(3, 6, 8))
  allowed <- vapply(seq_len(nrow(choices)), function(i) {
    third <- setdiff(c(3, 6, 8), choices$third_control[i])
    treated <- c(choices$first[i], choices$second[i], third, 9, 10, 12)
    as.numeric(seq_along(district) %in% treated)
  }, numeric(length(district)))
  expect_equal(ncol(unique(allowed, MARGIN = 2)), 2 * 3 * 3)
  z <- allowed[, 1]
  sums <- crossprod(allowed, scores)
  mu <- colMeans(sums)
  centered <- sweep(sums, 2, mu)
  # We have the entire randomization distribution, so divide by 18.
  V <- crossprod(centered) / nrow(sums)

  # All three labelings put the districts in the same order. Level 7
  # has no schools, so it cannot change the design.
  labels <- list(district, 1e15 + (district - 1L), factor(district, levels = 1:7))
  for (sampler in c("R", "cpp", "cpp_pairs")) {
    # Reconstruct independent choices so a sampler that always returns
    # the observed assignment cannot pass by preserving treatment counts.
    set.seed(427)
    expected <- replicate(32, {
      if (sampler == "R") {
        first <- c(1, 4)[sample.int(2, 1)]
        second <- c(2, 5, 7)[sample.int(3, 1)]
        third <- c(3, 6, 8)[sample.int(3, 2)]
      } else {
        # cpp_pairs uses the low bit of a 30-bit integer for the pair.
        if (sampler == "cpp_pairs") {
          bit <- (sample.int(2^30, 1, replace = TRUE) - 1) %% 2
          first <- c(1, 4)[1 + bit]
        } else {
          first <- c(1, 4)[sample.int(2, 1, replace = TRUE)]
        }
        second <- c(2, 5, 7)[sample.int(3, 1, replace = TRUE)]
        # C++ numbers the subsets (3,6), (3,8), (6,8) in that order.
        omitted <- c(8, 6, 3)[sample.int(3, 1, replace = TRUE)]
        third <- setdiff(c(3, 6, 8), omitted)
      }
      as.numeric(seq_along(district) %in% c(first, second, third, 9, 10, 12))
    })
    for (ids in labels) {
      set.seed(427)
      draws <- blocked_randomization_batches(z, ids, 32, sampler = sampler)()
      expect_identical(draws, expected)
      if (sampler != "R") {
        set.seed(427)
        sampled <- sample_rank_sums(scores, z, 32, strata = ids, sampler = sampler)
        expect_identical(sampled, crossprod(expected, scores))
      }
    }
  }

  for (ids in labels) {
    for (j in seq_len(ncol(scores))) {
      cg <- fastperm_linear_cgf(scores[, j], z, ids)
      expect_equal(c(cg$supmin, cg$supmax), range(sums[, j]))
      expect_equal(cg$mean, mu[[j]])
      expect_equal(cg$variance, V[j, j])
      expect_equal(cg$cgf(0.1), log(mean(exp(0.1 * sums[, j]))))
    }
    joint <- fastperm_linear_cgf_mv(scores, z, ids)
    expect_equal(unname(joint$mean), unname(mu))
    expect_equal(unname(joint$cov), unname(V))
    # A nonzero weight on both sums checks their dependence away from zero.
    weights <- c(0.1, -0.2)
    expect_equal(joint$cgf(weights), log(mean(exp(sums %*% weights))))
  }
})

test_that("relabeling pairs preserves both quadratic approximations", {
  # Each pair contributes +1 or -1 with equal probability. We observed
  # five positive scores and one negative, so Q = (5 - 1)^2 / 6.
  # Above the mean of 1 the saddlepoint method groups the pairs again.
  pair <- rep(1:6, 2)
  ids <- c(1:4, 1e15, 1e15 + 1)[pair]
  scores <- matrix(rep(c(1, -1), each = 6), ncol = 1)
  z <- as.numeric(seq_along(pair) %in% c(1:5, 12))
  # For k positive scores there are choose(6, k) assignments.
  # Use the same tail approximation with the exact distribution of Q
  # to check the grouping separately from the approximation error.
  k <- rep(0:6, choose(6, 0:6))
  Q <- (2 * k - 6)^2 / 6
  KQ <- function(theta) { log(mean(exp(theta * Q))) }
  reference <- .quad_spa_upper(KQ, 16 / 6, mean(Q), 1)

  for (method in c("gaussian", "saddlepoint")) {
    ordinary <- fastperm_spa_quadratic(scores, z, pair, method = method)
    relabeled <- fastperm_spa_quadratic(scores, z, ids, method = method)
    expect_equal(ordinary$statistic, 16 / 6)
    expect_equal(relabeled$statistic, 16 / 6)
    # Compare p-values within each method because both are approximations.
    expect_true(ordinary$p.value > 0 && ordinary$p.value < 1)
    expect_equal(relabeled$p.value, ordinary$p.value)
    if (method == "gaussian") {
      gaussian <- ordinary$p.value
    } else {
      # A fallback to the Gaussian result would skip the grouping check.
      expect_gt(abs(ordinary$p.value - gaussian), 1e-6)
      expect_equal(ordinary$p.value, unname(reference["lr"]), tolerance = 1e-6)
      expect_equal(ordinary$p.value.rstar, unname(reference["rstar"]), tolerance = 1e-6)
      expect_equal(relabeled$p.value.rstar, ordinary$p.value.rstar)
    }
  }
})
