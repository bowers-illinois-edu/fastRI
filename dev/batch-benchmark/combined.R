# One timed test in an isolated R process. run-combined.py compares
# every sum and the state of R's random number generator after each pair.
library(fastRI)

matrix_sums <- function(scores, z, B, block) {
  if (is.null(block)) {
    draw <- complete_randomization_batches(length(z), sum(z), B, sampler = "cpp")
  } else {
    draw <- blocked_randomization_batches(z, block, B, sampler = "cpp")
  }
  sums <- matrix(0, B, ncol(scores), dimnames = list(NULL, colnames(scores)))
  done <- 0L
  while (done < B) {
    # One matrix multiplication for all scores. Release the assignment
    # batch as soon as we have its sums.
    part <- crossprod(draw(), scores)
    sums[done + seq_len(nrow(part)), ] <- part
    done <- done + nrow(part)
  }
  stopifnot(done == B)
  sums
}

elapsed <- function(start) {
  as.numeric(difftime(Sys.time(), start, units = "secs"))
}

cmrss_test <- function(y, z, B, compute) {
  start <- Sys.time()
  n <- length(z)
  methods <- lapply(c(2, 6, 10, 30), function(s) {
    list(name = "Stephenson", s = s, scale = FALSE)
  })
  scores <- lapply(methods, function(method) {
    CMRSS:::whole_rank_score(n, method)
  })
  digits <- do.call(cbind, lapply(scores, unclass))
  drawing <- Sys.time()
  sums <- compute(digits, z, B, NULL)
  seconds <- elapsed(drawing)
  combining <- Sys.time()
  group <- rep(seq_along(scores), vapply(scores, ncol, integer(1)))
  null <- lapply(seq_along(scores), function(j) {
    parts <- sums[, group == j, drop = FALSE]
    stats <- RIQITE:::new_whole(RIQITE:::whole_carry(parts))
    CMRSS:::whole_null(stats, scores[[j]])
  })
  p <- CMRSS::comb_p_val_cre(z, y, n, 0, methods, stat.null.mult = null, nperm = B)
  times <- data.frame(method = "combined", p = p, scoring = seconds,
                      combining = elapsed(combining), total = elapsed(start))
  list(sums = sums, times = times)
}

riposte_test <- function(y, z, B, compute) {
  start <- Sys.time()
  block <- rep(seq_len(length(z) / 50), each = 50)
  # In a block of 50, twice the centered ranks have mean zero. Their
  # squares have mean 833. Both centered columns are whole numbers.
  reps <- list(ranks = function(x) { 2 * rank(x) - 51 },
               distance = function(x) { (2 * rank(x) - 51)^2 })
  scores <- riposte::riposte_score_matrix(y, block, reps)$scores
  moments <- riposte::riposte_sw_moments(scores, z, block)
  mu <- moments$mu
  Sigma <- moments$Sigma
  drawing <- Sys.time()
  sums <- compute(scores, z, B, block)
  seconds <- elapsed(drawing)
  joint <- rbind(crossprod(z, scores), sums)
  shared <- elapsed(start)

  # Each separate p-value includes the cost of the common table once.
  # Include the quadratic in the default two-sided minimum-p test.
  methods <- list(
    quadratic = function() { riposte:::riposte_quadratic_from_T(joint, mu, Sigma) },
    cauchy = function() { riposte:::riposte_cauchy_from_T(joint) },
    hybrid = function() { riposte:::riposte_hybrid_from_T(joint, mu, Sigma) },
    maximum = function() { riposte:::riposte_max_from_T(joint, mu, sqrt(diag(Sigma))) },
    minimum_p = function() {
      riposte:::riposte_minp_from_T(joint, mu = mu, Sigma = Sigma, quadratic = TRUE)
    }
  )
  times <- lapply(names(methods), function(method) {
    combining <- Sys.time()
    p <- methods[[method]]()$p.value
    cost <- elapsed(combining)
    data.frame(method, p, scoring = seconds, combining = cost, total = shared + cost)
  })
  list(sums = sums, times = do.call(rbind, times))
}

args <- commandArgs(TRUE)
package <- args[1]
engine <- args[2]
B <- as.integer(args[3])
seed <- as.integer(args[4])
directory <- args[5]
run <- switch(package, CMRSS = cmrss_test, riposte = riposte_test)
compute <- switch(engine, matrix = matrix_sums, direct = fastRI:::sample_rank_sums)
n <- switch(package, CMRSS = 500L, riposte = 100000L)
RNGkind("Mersenne-Twister", sample.kind = "Rejection")
set.seed(63)
y <- sample.int(n)
z <- rep(rep(1:0, each = 25), n / 50)
# Force arguments and load package code before starting either clock.
invisible(run(1:100, z[1:100], 10L, compute))
invisible(gc())
set.seed(seed)
result <- run(y, z, B, compute)
times <- result$times
stopifnot(nrow(result$sums) == B, all(is.finite(times$p)),
          all(times$p >= 0 & times$p <= 1), all(times$total >= times$scoring))
saveRDS(list(unname(result$sums), .Random.seed, times$p),
        file.path(directory, "check.rds"), version = 2, compress = FALSE)
write.csv(data.frame(package, engine, n, B, seed, times),
          file.path(directory, "times.csv"), row.names = FALSE)
