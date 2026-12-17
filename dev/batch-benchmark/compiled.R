# Run in a fresh process with an optimized installation in a temporary
# library. The same integer-valued outcome is used on both machines.
library(fastRI)
stopifnot(packageVersion("fastRI") >= "0.0.0.9004")
message(R.version.string, ", fastRI ", packageVersion("fastRI"))
RNGkind("Mersenne-Twister", sample.kind = "Rejection")

# Include constructor setup, drawing, scoring and the upper-tail p-value.
# Only one batch and a running count are needed. Count the observed
# assignment once in addition to any times we draw it by chance.
test_sum <- function(design, sampler, z, strata, y, B) {
  observed <- drop(crossprod(y, z))
  if (design == "complete") {
    draw <- complete_randomization_batches(length(z), sum(z), B, sampler = sampler)
  } else {
    draw <- blocked_randomization_batches(z, strata, B, sampler = sampler)
  }
  hits <- 0
  done <- 0
  repeat {
    batch <- draw()
    if (is.null(batch)) {
      break
    }
    hits <- hits + sum(crossprod(y, batch) >= observed)
    done <- done + ncol(batch)
  }
  stopifnot(done == B)
  c(hits, (1 + hits) / (B + 1))
}

n <- 100000L
z <- rep(rep(c(1, 0), each = 25), n / 50)
strata <- rep(seq_len(n / 50), each = 50)
set.seed(63)
y <- as.double(sample.int(n))
cat("design,units,draws,sampler,seed,seconds,hits,p\n")
for (design in c("complete", "blocked")) {
  for (sampler in c("R", "cpp")) {
    invisible(test_sum(design, sampler, z, strata, y, 2))
  }
  for (B in c(1000, 10000)) {
    order <- if (B == 1000) { c("R", "cpp") } else { c("cpp", "R") }
    for (sampler in order) {
      invisible(gc())
      set.seed(901)
      start <- Sys.time()
      result <- test_sum(design, sampler, z, strata, y, B)
      elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      cat(sprintf("%s,%d,%d,%s,901,%.6f,%d,%.17g\n",
                  design, n, B, sampler, elapsed, result[1], result[2]))
      flush(stdout())
    }
  }
}
