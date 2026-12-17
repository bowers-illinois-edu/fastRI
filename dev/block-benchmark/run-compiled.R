# Run from the package root. Compile and check before timing.
library(coin)
source("dev/block-benchmark/test-compiled.R")
scope <- new.env(parent = environment(batched_sigma_x_test))
scope$blocked_randomization_batches <- prototype$compiled_blocked_batches
compiled <- batched_sigma_x_test
environment(compiled) <- scope
compiled <- compiled(ri)

measure <- function(n, B, seed) {
  # Same five covariates and observed assignment as run-full.R.
  set.seed(if (n == 10000) { 63 } else { 102 })
  X <- matrix(rnorm(n * 5), n)
  block <- factor(rep(seq_len(n / 50), each = 50))
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  tests <- list(RItools = ri$sigma_x_test, compiled = compiled)
  order <- c("RItools", "compiled", "coin")
  if (seed == 902) {
    order <- rev(order)
  }
  results <- states <- list()
  elapsed <- numeric()
  for (method in order) {
    set.seed(seed)
    elapsed[method] <- system.time({
      if (method == "coin") {
        fit <- independence_test(X ~ z | block, teststat = "quadratic",
                                 distribution = approximate(nresample = B))
        coin_p <- as.numeric(pvalue(fit))
      } else {
        results[[method]] <- tests[[method]](X, block, z, null = "simulate",
                                              n_simulate = B)
      }
    })[["elapsed"]]
    states[[method]] <- .GlobalEnv$.Random.seed
  }
  a <- results$RItools
  b <- results$compiled
  # Coin uses different draws. Only the scaled observed statistic must agree.
  stopifnot(isTRUE(all.equal(as.numeric(statistic(fit)), a$statistic * 4 / n)),
            identical(states$RItools, states$compiled),
            length(b$null_draws) == B, identical(a$statistic, b$statistic),
            all(abs(a$null_draws - b$null_draws) <= 1e-10 * pmax(1, abs(a$null_draws))),
            identical(a$null_draws >= a$statistic, b$null_draws >= b$statistic),
            identical(a$p.value, b$p.value))
  data.frame(n, draws = B, seed, first = order[1], RItools = elapsed[["RItools"]],
             compiled = elapsed[["compiled"]], coin = elapsed[["coin"]],
             p = b$p.value, coin_p, max_diff = max(abs(a$null_draws - b$null_draws)))
}

out <- commandArgs(trailingOnly = TRUE)
stopifnot(length(out) == 1L, !file.exists(out))
for (n in c(10000, 100000)) {
  for (B in c(1000, 10000)) {
    for (seed in 901:902) {
      row <- measure(n, B, seed)
      print(row)
      write.table(row, out, sep = ",", row.names = FALSE,
                  col.names = !file.exists(out), append = file.exists(out))
    }
  }
}
cat("finished\n")
