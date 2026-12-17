library(testthat)
source("designs.R")
source("decision.R")
source("analysis.R")

# The endpoint just over 2% has to be the NEXT whole person.
# At each end we also time one count where both builds do the same work.
test_that("the four original sizes include the boundary and both controls", {
  expected <- list(
    "2500" = c(50, 51, 56, 62, 68, 75, 81, 87, 93, 100, 101),
    "4096" = c(81, 82, 92, 102, 112, 122, 133, 143, 153, 163, 164),
    "5000" = c(100, 101, 112, 125, 137, 150, 162, 175, 187, 200, 201),
    "12500" = c(250, 251, 281, 312, 343, 375, 406, 437, 468, 500, 501)
  )
  d <- designs()
  expect_equal(nrow(d), 44)
  for (name in names(expected)) {
    rows <- d[d$n == as.numeric(name), ]
    rows <- rows[order(rows$m), ]
    expect_equal(rows$m, expected[[name]])
    expect_identical(rows$changed, c(FALSE, rep(TRUE, 9), FALSE))
  }
})

test_that("paired seeds must agree before we count a gain or a slowdown", {
  # A 5% median saving alone can coincide with two losses.
  pair <- data.frame(seed = rep(961:964, 2), build = rep(c("two", "four"), each = 4),
                     elapsed = c(110, 120, 130, 140, 100, 110, 120, 150))
  # Shuffle the rows. A positional comparison would miscount the wins.
  a <- compare_pair(pair[c(4, 3, 2, 1, 5:8), ])
  expect_equal(a$wins, 3)
  expect_equal(a$saved, 100 * (1 - 115 / 125))
  expect_true(a$gain)
  expect_false(a$loss)
  pair$elapsed <- c(rep(100, 4), 50, 51, 103, 104)
  expect_false(compare_pair(pair)$gain)
  pair$elapsed[5:8] <- 95
  expect_true(compare_pair(pair)$gain)
  pair$elapsed[5:8] <- 96
  expect_false(compare_pair(pair)$gain)
  pair$elapsed[5:8] <- 110
  expect_true(compare_pair(pair)$loss)
  pair$seed[8] <- 965
  expect_error(compare_pair(pair))
  pair$seed[8] <- 963
  expect_error(compare_pair(pair))
})

test_that("later wins cannot hide a miss or a spurious control difference", {
  # Only 10,000 draws in both independent rounds on both computers
  # can support extending the cutoff. Keep the 1,000-draw run separate.
  g <- expand.grid(m = c(50, 51, 56, 62, 68, 75, 81, 87, 93, 100, 101), round = 1:3,
                   host = c("laptop", "koelsch"), stringsAsFactors = FALSE)
  g$n <- 2500
  g$changed <- g$m > 50 & g$m <= 100
  g$gain <- g$changed & g$round > 1
  g$loss <- FALSE
  expect_equal(last_supported(g), 100)
  for (machine in c("koelsch", "laptop")) {
    for (trial in 2:3) {
      one <- g$host == machine & g$round == trial
      failed <- g
      failed$gain[one & failed$m == 56] <- FALSE
      expect_equal(last_supported(failed[nrow(failed):1, ]), 51)
      # A difference in either direction at either unchanged count
      # could indicate a difference between sessions. Withhold this size.
      for (endpoint in c(50, 101)) {
        for (flag in c("gain", "loss")) {
          noisy <- g
          noisy[[flag]][one & noisy$m == endpoint] <- TRUE
          expect_true(is.na(last_supported(noisy)))
        }
      }
    }
  }
  expect_error(last_supported(g[-1, ]))
  expect_error(last_supported(subset(g, m != 56)))
  expect_error(last_supported(rbind(g, g[1, ])))
  expect_error(last_supported(subset(g, host == "laptop")))
  expect_error(last_supported(subset(g, round != 2)))
  g$gain <- FALSE
  expect_equal(last_supported(g), 50)
})
