# Time the same treated-sum test as time-direct.R. Include generation
# alone so we can separate the cost of returning assignment matrices.
source("dev/outcome-tests/direct.R")
source("dev/outcome-tests/run-test.R")
library(libcoin)
message(R.version.string, ", libcoin ", packageVersion("libcoin"))

trial <- function(method, sampler, z, block, y, B) {
  if (method != "generate") {
    return(run_test(method, z, block, y, B, sampler = sampler))
  }
  draw <- subset_batches(z, block, B, sampler = sampler)
  done <- 0
  repeat {
    batch <- draw()
    if (is.null(batch)) {
      break
    }
    done <- done + ncol(batch)
  }
  stopifnot(done == B)
  list(p = NA_real_)
}

methods <- c("generate", "matrix", "direct")
samplers <- c("default", "fair_bits")
runs <- rbind(expand.grid(method = methods, sampler = samplers, stringsAsFactors = FALSE),
              data.frame(method = "libcoin", sampler = "libcoin"))

# Check every tail comparison outside the timer. libcoin samples its
# own permutations and uses its own Monte Carlo p-value convention.
verify <- function(results) {
  for (sampler in samplers) {
    fits <- results[runs$sampler == sampler]
    a <- fits[[1]]
    b <- fits[[2]]
    d <- fits[[3]]
    stopifnot(identical(a$state, b$state), identical(b$state, d$state),
              identical(b$tail, d$tail), identical(b$p, d$p),
              isTRUE(all.equal(b$scores, d$scores, tolerance = 1e-12)))
  }
}

time_design <- function(design, n) {
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  width <- if (design == "complete") { n } else { 50L }
  block <- factor(rep(seq_len(n / width), each = width))
  set.seed(63)
  y <- rnorm(n)
  for (i in seq_len(nrow(runs))) {
    invisible(trial(runs$method[i], runs$sampler[i], z, block, y, 10))
  }
  for (B in c(1000L, 10000L)) {
    for (seed in 901:903) {
      # Reverse order, then interleave samplers on the third run.
      indices <- switch(seed - 900L, 1:7, 7:1, c(3, 6, 1, 7, 4, 2, 5))
      results <- vector("list", nrow(runs))
      for (i in indices) {
        method <- runs$method[i]
        sampler <- runs$sampler[i]
        set.seed(seed)
        elapsed <- system.time({
          fit <- trial(method, sampler, z, block, y, B)
        })
        fit$state <- .Random.seed
        results[[i]] <- fit
        if (method != "generate") {
          stopifnot(is.finite(fit$p), fit$p >= 0, fit$p <= 1)
        }
        cat(design, n, B, seed, sampler, method, elapsed[["elapsed"]],
            sprintf("%.12g", fit$p), sep = ",")
        cat("\n")
        flush(stdout())
      }
      verify(results)
    }
  }
}

cat("design,units,draws,seed,sampler,method,seconds,p\n")
for (design in c("complete", "blocked")) {
  time_design(design, 100000L)
}
