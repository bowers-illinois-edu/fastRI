# Source both versions in separate environments so each uses its own helpers.
source("R/assignment-batches.R")
source("R/complete-randomization.R")
generators <- lapply(c(before = "before.R", after = "R/blocked-randomization.R"),
                     function(path) {
  env <- new.env()
  sys.source(path, envir = env)
  env$blocked_randomization_batches
})

# Compare every assignment and the final RNG state outside the timed section.
measure <- function(width, seed, order, n = 10000, size = 100) {
  block <- rep(seq_len(n / width), each = width)
  z <- rep(rep(c(1, 0), each = width / 2), n / width)
  results <- list()
  elapsed <- numeric()
  for (method in order) {
    set.seed(seed)
    elapsed[method] <- system.time({
      draw <- generators[[method]](z, block, 2 * size, size)
      first <- draw()
      second <- draw()
    })[["elapsed"]]
    results[[method]] <- list(first, second, .Random.seed)
  }
  stopifnot(identical(results$before, results$after))
  data.frame(width, seed, first_method = order[1],
             before = elapsed[["before"]], after = elapsed[["after"]])
}

# Exercise both ways of drawing before collecting times.
for (width in c(2, 10, 50)) {
  invisible(measure(width, 900, names(generators), n = 500, size = 5))
}
set.seed(902)
jobs <- expand.grid(width = c(2, 10, 50), seed = 901:907)
jobs <- jobs[sample(nrow(jobs)), ]
orders <- replicate(nrow(jobs), sample(names(generators)), simplify = FALSE)
# Run each seed in both orders because the second run can be faster.
times <- c(Map(measure, jobs$width, jobs$seed, orders),
           Map(measure, jobs$width, jobs$seed, lapply(orders, rev)))
x <- do.call(rbind, times)
write.csv(x, "names.csv", row.names = FALSE)
print(aggregate(cbind(before, after) ~ width, x, median))
cat("finished\n")
