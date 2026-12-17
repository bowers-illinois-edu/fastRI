# Compare complete tests. Run in a fresh R process for each compiler setting.
source("dev/outcome-tests/test-direct.R")
source("dev/outcome-tests/test-subsets.R")
library(libcoin)
message("libcoin ", packageVersion("libcoin"), " from ", find.package("libcoin"))

source("dev/outcome-tests/run-test.R")

# Warm up both R and compiled calls before timing.
methods <- c("matrix", "direct", "libcoin")
for (method in methods) {
  invisible(run_test(method, rep(c(0, 1), 50), factor(rep(1:2, each = 50)), as.double(1:100), 10))
}
cat("design,units,draws,seed,method,seconds,p\n")
time_design <- function(n, design) {
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  width <- if (design == "complete") { n } else { 50L }
  block <- factor(rep(seq_len(n / width), each = width))
  set.seed(63)
  y <- rnorm(n)
  for (B in c(1000L, 10000L)) {
    for (seed in 901:903) {
      # Each method goes first, second and third once per design.
      methods <- c(methods[-1], methods[1])
      results <- list()
      for (method in methods) {
        set.seed(seed)
        elapsed <- system.time({ fit <- run_test(method, z, block, y, B) })
        fit$state <- .Random.seed
        results[[method]] <- fit
        stopifnot(is.finite(fit$p), fit$p >= 0, fit$p <= 1)
        cat(design, n, B, seed, method, elapsed[["elapsed"]], sprintf("%.12g", fit$p),
            sep = ",", fill = FALSE)
        cat("\n")
        flush(stdout())
      }
      a <- results$matrix
      b <- results$direct
      stopifnot(identical(a$state, b$state), identical(a$tail, b$tail),
                isTRUE(all.equal(a$scores, b$scores, tolerance = 1e-12)))
    }
  }
}

for (design in c("complete", "blocked")) {
  for (n in c(10000L, 100000L)) {
    time_design(n, design)
  }
}
