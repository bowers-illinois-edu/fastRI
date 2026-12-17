# Use the private build from ../strata. Its cpp and cpp_pairs names force
# the half and 3/8 starts. Never use these aliases in the public package.
library(testthat)
library(fastRI)
source("boundary.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("we count draws inside R, including rejected integers", {
  # R keeps 10 of 16 bits at 1024 but needs 11 at 1025. The 30-bit
  # starting words always need two calls to unif_rand. At exactly
  # 16 requested bits R also uses two calls in its current loop.
  expect_equal(uniforms(c(1023, 1024, 1025, 2^30, 65536)),
               c(1024/1023, 1, 2048/1025, 2, 2))
  # Direct selection reduces the number of remaining choices each time.
  expect_equal(work(1025, 2, "direct")$uniforms, 2048/1025 + 1)
  expect_equal(work(1024, 2, "direct")$uniforms, 1 + 1024/1023)
  for (n in 1023:1025) {
    for (method in c("direct", "eighths", "fair")) {
      expect_equal(work(n, 410, method), work(n, n - 410, method))
    }
  }
})

test_that("the two starts differ in both initial draws and correction attempts", {
  # Independently average over the counts a correction must visit.
  # Uniform proposals include visits to units that cannot switch.
  for (n in 1023:1025) {
    for (method in c("eighths", "fair")) {
      q <- if (method == "fair") { 1/2 } else { 3/8 }
      first <- if (method == "fair") { 35 } else { 105 }
      up <- 0:409
      down <- 411:n
      proposals <- sum(pbinom(up, n, q) * n / (n - up)) +
        sum(pbinom(down - 1, n, q, lower.tail = FALSE) * n / down)
      w <- work(n, 410, method)
      expect_equal(w$calls, first + proposals)
      choices <- if (n == 1025) { 2048 } else { 1024 }
      expect_equal(w$uniforms, 2 * first + proposals * choices / n)
    }
  }
})

test_that("each timed task uses the same design and seed as the R reference", {
  # Substitute the private study's R references for the C++ choices.
  # A repeated score gives ties. Ranks and the last unit reveal errors
  # from dropping or accidentally using part of the last 30-bit word.
  source("reference.R", local = TRUE)
  expect_identical(targets, c(320L, 330L, 410L, 440L, 451L))
  for (n in 1023:1025) {
    scores <- score_matrix(n)
    expect_equal(unname(scores), cbind((seq_len(n) %% 5) - 2,
                                      seq_len(n), as.numeric(seq_len(n) == n)))
    for (m in targets) {
      for (method in c("direct", "eighths", "fair")) {
        set.seed(917)
        expected <- replicate(9, { one_draw(n, m, method) })
        after <- .GlobalEnv$.Random.seed
        expect_true(all(colSums(expected) == m))
        for (task in c("labels", "one", "three")) {
          set.seed(917)
          actual <- request(n, m, method, task, 9L, batch = 4L)
          expect_identical(.GlobalEnv$.Random.seed, after)
          if (task == "labels") {
            expect_identical(do.call(cbind, actual), expected)
          } else {
            k <- if (task == "one") { 1 } else { 3 }
            expect_identical(actual, crossprod(expected, scores[, seq_len(k), drop = FALSE]))
          }
        }
      }
    }
  }
})

test_that("we compare like tasks and require every method for each seed", {
  # One case where the median beats the minimum as a guide to routine
  # speed. A tie for first must count for either selected method.
  x <- expand.grid(n = 1023:1025, m = targets, seed = 901:903,
                   task = c("labels", "one", "three"),
                   method = c("direct", "eighths", "fair"),
                   stringsAsFactors = FALSE)
  x$elapsed <- ifelse(x$method == "direct", ifelse(x$seed == 901, 1, 9),
                      ifelse(x$method == "fair", 2, 3))
  x$elapsed[x$task == "three" & x$method == "eighths"] <- 1
  x$elapsed[x$task == "labels" & x$method == "fair"] <- 3
  d <- times(x[nrow(x):1, ])
  expect_equal(nrow(d), 45)
  expect_true(all(d$direct == 9))
  # The smaller group with 440 treated crosses 43% in a single step.
  expect_equal(subset(d, task == "one" & n == 1023 & m == 440)$ratio, 1)
  expect_equal(subset(d, task == "one" & n == 1024 & m == 440)$ratio, 3/2)
  expect_equal(subset(d, task == "one" & n == 1025 & m == 320)$ratio, 9/2)
  expect_equal(subset(d, task == "three" & n == 1024 & m == 440)$ratio, 1)
  expect_equal(subset(d, task == "labels" & n == 1024 & m == 440)$ratio, 1)
  expect_error(times(x[-1, ]))
  expect_error(times(rbind(x, x[1, ])))
  expect_error(times(subset(x, n != 1023)))
  expect_error(times(subset(x, m != 320)))
  expect_error(times(subset(x, seed != 903)))
})

test_that("the two machines agree on ordered results and the next random draw", {
  # Timing may differ. Match all rows by design, task, method and seed.
  x <- expand.grid(n = 1023:1025, m = targets, seed = 901:903,
                   task = c("labels", "one", "three"),
                   method = c("direct", "eighths", "fair"),
                   stringsAsFactors = FALSE)
  x$hash <- as.character(seq_len(nrow(x)))
  x$rng <- rev(x$hash)
  x$elapsed <- 1
  y <- x[nrow(x):1, ]
  y$elapsed <- 2
  expect_true(agree(x, y))
  bad <- y
  bad$hash[1] <- "wrong"
  expect_error(agree(x, bad))
  bad <- y
  bad$rng[2] <- "wrong"
  expect_error(agree(x, bad))
  expect_error(agree(x, y[-1, ]))
})
