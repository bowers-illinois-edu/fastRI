source("dev/block-benchmark/test-full.R")
tests <- list(RItools = ri$sigma_x_test, fastperm = batched_sigma_x_test(ri))

compare_full <- function(n, draws, seed) {
  # Choose synthetic examples near the 5 percent cutoff, before simulation.
  # Seeds 63 and 102 give standardized squared contrasts near 11 for
  # five independent normal covariates. This is not a size experiment.
  data_seed <- if (n == 10000) { 63 } else { 102 }
  set.seed(data_seed)
  X <- matrix(rnorm(n * 5), nrow = n)
  block <- factor(rep(seq_len(n / 50), each = 50))
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  order <- names(tests)
  if (seed == 902) {
    order <- rev(order)
  }
  elapsed <- numeric()
  result <- states <- list()
  for (method in order) {
    set.seed(seed)
    elapsed[method] <- system.time({
      result[[method]] <- tests[[method]](X, block, z, null = "simulate",
                                          n_simulate = draws)
    })[["elapsed"]]
    states[[method]] <- .Random.seed
  }
  a <- result$RItools
  b <- result$fastperm
  tail <- a$null_draws >= a$statistic
  stopifnot(length(tail) == draws, identical(states$RItools, states$fastperm),
            identical(a$statistic, b$statistic),
            all(abs(a$null_draws - b$null_draws) <= 1e-10 * pmax(1, abs(a$null_draws))),
            identical(tail, b$null_draws >= b$statistic),
            identical(a$p.value, b$p.value),
            a$p.value == (sum(tail) + 1) / (draws + 1))
  data.frame(n, draws, seed, data_seed, first = order[1],
             RItools = elapsed[["RItools"]], fastperm = elapsed[["fastperm"]],
             observed = a$statistic, hits = sum(tail), p = a$p.value,
             max_diff = max(abs(a$null_draws - b$null_draws)))
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
n <- as.integer(args[1])
seed <- as.integer(args[2])
stopifnot(n %in% c(10000, 100000), seed %in% 901:902)
for (draws in c(1000, 10000)) {
  x <- compare_full(n, draws, seed)
  print(x)
  write.csv(x, sprintf("full-%d-%d-%d.csv", n, seed, draws), row.names = FALSE)
}
cat("finished\n")
