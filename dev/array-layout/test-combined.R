library(testthat)
source("summary.R")

test_that("each direct comparison must clear the cutoff in four runs", {
  expect_identical(winner(rep(1.1, 4)), "small")
  expect_identical(winner(rep(1/1.1, 4)), "full")
  expect_identical(winner(c(2, 2, 2, 1.0999)), "mixed")
  expect_identical(winner(c(.8, .8, .8, 1/1.1 + .0001)), "mixed")
  expect_identical(winner(c(2, 2, 2, NA)), "fallback")
  expect_error(winner(c(2, 2, 2)))
})

test_that("two R processes on each host timed all the same cases", {
  files <- c("laptop-1.csv", "laptop-2.csv", "koelsch-1.csv", "koelsch-2.csv")
  x <- do.call(rbind, lapply(files, read.csv))
  expect_setequal(x$host, c("laptop", "koelsch"))
  expect_setequal(x$session, 1:2)
  expect_true(all(tapply(x$pid, x$host, function(v) { length(unique(v)) == 2L })))
  s <- compare_layouts(x)
  expect_true(all(with(s, table(case, host, session, reduced, budget)) == 1))
  expect_equal(nrow(s), 55 * 4 * 2 * 2)
  tab <- decisions(s)
  expect_equal(nrow(tab), 55 * 2 * 2)
  expect_true(all(with(tab, table(case, reduced, budget)) == 1))
  for (i in seq_len(nrow(tab))) {
    row <- tab[i, ]
    sub <- s[s$case == row$case & s$reduced == row$reduced & s$budget == row$budget, ]
    expect_length(unique(paste(sub$host, sub$session)), 4)
    expect_identical(row$winner, winner(sub$direct))
    expect_identical(row$policy, winner(sub$ratio))
  }
})
