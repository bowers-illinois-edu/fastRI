# We use new stratum sizes to check the prediction in docs/sampler-hardware.md.
# No actual times from the four held out designs enter these tests.
library(testthat)
source("predict.R")

test_that("only the 820-treated design crosses 2048 before prediction", {
  initial <- designs_for("initial")
  held <- designs_for("held")
  key <- function(x) { paste(x$n, x$m) }
  all_counts <- c(640, 660, 820, 880, 902)
  expect_equal(nrow(initial), 11)
  expect_equal(nrow(held), 4)
  expect_setequal(key(initial), c(paste(2047, all_counts), paste(2048, all_counts),
                                  "2049 820"))
  expect_setequal(key(held), paste(2049, c(640, 660, 880, 902)))
  expect_error(designs_for("other"))
})

# Vary the change in the time for the half start by output.
# The median of the three seeds should ignore the outlying third time.
mock_times <- function(phase) {
  x <- merge(designs_for(phase),
             expand.grid(seed = 901:903, task = c("labels", "one", "three"),
                         method = c("direct", "eighths", "fair"),
                         stringsAsFactors = FALSE))
  x$B <- 10000
  x$elapsed <- ifelse(x$method == "direct", 10, ifelse(x$method == "fair", 3, 4))
  delta <- c(labels = 1, one = 2, three = 3)
  i <- x$n == 2049 & x$m == 820 & x$method == "fair"
  x$elapsed[i] <- x$elapsed[i] + delta[x$task[i]]
  x$elapsed[x$seed == 901] <- x$elapsed[x$seed == 901] - 0.2
  x$elapsed[x$seed == 903] <- 100
  x
}

test_that("we freeze all three predictions from the intended measurements", {
  x <- mock_times("initial")
  p <- forecast(x[nrow(x):1, ])
  expect_equal(nrow(p), 12)
  # Independently sum the chances of passing each possible count.
  attempts <- function(m, q) {
    up <- 0:(m - 1)
    down <- (m + 1):2049
    sum(2049 / (2049 - up) * pbinom(up, 2049, q)) +
      sum(2049 / down * pbinom(down - 1, 2049, q, lower.tail = FALSE))
  }
  for (m in c(640, 660, 880, 902)) {
    for (task in c("labels", "one", "three")) {
      row <- p[p$m == m & p$task == task, ]
      change <- match(task, c("labels", "one", "three"))
      scale <- change / attempts(820, 1/2)
      expected <- c(10, 4 + scale * attempts(m, 3/8), 3 + scale * attempts(m, 1/2))
      expect_equal(c(row$direct, row$eighths, row$fair), expected)
      expect_identical(row$pick, c("direct", "eighths", "fair")[which.min(expected)])
    }
  }
  # Perturb one baseline, leaving all other forecasts unchanged.
  y <- x
  i <- y$n == 2048 & y$m == 660 & y$task == "one" & y$method == "direct"
  y$elapsed[i] <- y$elapsed[i] + 2
  changed <- forecast(y[nrow(y):1, ])
  expected <- p
  expected$direct[expected$m == 660 & expected$task == "one"] <- 12
  expect_equal(changed, expected)
  # 2047 is a control. Changing it must not influence the predictions.
  x$elapsed[x$n == 2047] <- 0.1
  expect_equal(forecast(x[nrow(x):1, ]), p)
  expect_error(forecast(rbind(x, mock_times("held"))))
  expect_error(forecast(x[-1, ]))
  expect_error(forecast(rbind(x, x[1, ])))
  x$B[1] <- 1000
  expect_error(forecast(x))
})

test_that("we score the saved choices and count ties for first", {
  p <- forecast(mock_times("initial"))
  # Supply deliberate misses. Recomputing the winners after unblinding
  # would hide them. The fixed percentages select direct only at 640,
  # eighths at 660 and 880 and the fair start at 902.
  p$pick <- "direct"
  x <- mock_times("held")
  x$elapsed[x$task == "labels" & x$method == "direct"] <- 3
  r <- evaluate(p[nrow(p):1, ], x)
  expect_equal(nrow(r), 12)
  expect_equal(sum(r$ratio == 1), 4)
  expect_equal(r$ratio[r$task == "one"], rep(10/3, 4))
  expect_equal(r$fixed[r$task == "one"][order(r$m[r$task == "one"])],
               c(10/3, 4/3, 4/3, 1))
  p$pick[p$m == 902 & p$task == "one"] <- "fair"
  p$pick[p$m == 660 & p$task == "three"] <- "eighths"
  r <- evaluate(p[nrow(p):1, ], x)
  expect_equal(subset(r, m == 902 & task == "one")$ratio, 1)
  expect_equal(subset(r, m == 660 & task == "three")$ratio, 4/3)
  expect_equal(subset(r, m == 660 & task == "one")$ratio, 10/3)
  expect_error(evaluate(p[-1, ], x))
  expect_error(evaluate(rbind(p, p[1, ]), x))
  expect_error(evaluate(p, x[-1, ]))
  expect_error(evaluate(p, rbind(x, x[1, ])))
  expect_error(evaluate(p, rbind(x, mock_times("initial"))))
})

test_that("neither machine can start early with just its own predictions", {
  p <- forecast(mock_times("initial"))
  both <- rbind(data.frame(machine = "laptop", p), data.frame(machine = "koelsch", p))
  path <- tempfile()
  expect_error(check_saved(path))
  write.csv(both, path, row.names = FALSE)
  expect_true(check_saved(path))
  write.csv(both[-1, ], path, row.names = FALSE)
  expect_error(check_saved(path))
  both$machine <- "koelsch"
  write.csv(both, path, row.names = FALSE)
  expect_error(check_saved(path))
})
