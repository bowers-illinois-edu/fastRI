# Use the same package and R environment as the assignment comparison.
# We measure each storage method once per trial. Budgets that select
# the same method also allocate the same space for the two arrays.
f <- getFromNamespace(".exact_linear_tail", "fastRI")
directory <- commandArgs(TRUE)[1]
stopifnot(dir.exists(directory))
budgets <- c(0, 2, 8, 16, 32, 64)
sizes <- list()
times <- list()

# The smallest max_states at which the existing code succeeds gives
# the peak number of unresolved (treated count, sum) combinations.
# Find it outside the timing. Only the documented limit error counts.
states_needed <- function(y, z, expected) {
  fits <- function(limit) {
    tryCatch({
      answer <- f(y, z, max_states = limit, max_array_bytes = 64 * 2^20)
      stopifnot(abs(answer / expected - 1) < 1e-10)
      TRUE
    }, error = function(e) {
      if (grepl("would exceed max_states", conditionMessage(e), fixed = TRUE)) {
        return(FALSE)
      }
      stop(e)
    })
  }
  low <- 0L
  high <- 1L
  while (!fits(high)) {
    low <- high
    high <- min(100000L, 2L * high)
    stopifnot(high > low)
  }
  while (high - low > 1L) {
    mid <- (low + high) %/% 2L
    if (fits(mid)) {
      high <- mid
    } else {
      low <- mid
    }
  }
  high
}

measure <- function(y, z, budget, expected, k) {
  values <- numeric(k)
  invisible(gc())
  start <- proc.time()
  for (i in seq_len(k)) {
    values[i] <- f(y, z, max_array_bytes = budget)
  }
  dt <- proc.time() - start
  stopifnot(all(is.finite(values)), all(abs(values / expected - 1) < 1e-10))
  data.frame(calls = k, elapsed = unname(dt["elapsed"]),
             cpu = sum(dt[c("user.self", "sys.self")]))
}

# Start one point below the maximum. For larger losses shift every
# selected rank down by the same amount. These are actual assignments.
cases <- list(center = 33:96, cutoff = c(38:75, 77:102), farther = 55:118)
for (loss in c(1, 4, 8, 16, 32, 64, 128, 256, 512)) {
  cases[[paste0("loss", loss)]] <- if (loss <= 64) {
    c(65 - loss, 66:128)
  } else {
    (65:128) - loss / 64
  }
}
for (scale in c(1, 8, 16, 32)) {
  cases[[paste0("scale", scale)]] <- 21:52
}

for (name in names(cases)) {
  scaled <- startsWith(name, "scale")
  scale <- if (scaled) { as.numeric(sub("scale", "", name)) } else { 1 }
  n <- if (scaled) { 64L } else { 128L }
  m <- n %/% 2L
  ranks <- cases[[name]]
  y <- seq_len(n) * scale
  z <- as.integer(seq_len(n) %in% ranks)
  stopifnot(sum(z) == m)
  u <- 0:(m * m)
  mass <- stats::dwilcox(u, m, m)
  observed <- sum(ranks) - sum(seq_len(m))
  expected <- sum(mass[u >= observed]) / sum(mass)
  stopifnot(expected > 0, abs(sum(mass) - 1) < 1e-10)
  states <- states_needed(y, z, expected)
  bytes <- 2 * (m + 1) * (1 + sum(y[(m + 1):n])) *
    .Machine$sizeof.longdouble
  for (mib in budgets) {
    budget <- mib * 2^20
    fit <- f(y, z, max_array_bytes = budget, diagnostics = TRUE)
    use <- bytes <= budget
    stopifnot(fit$storage == if (use) { "array" } else { "map" },
              fit$array_bytes == if (use) { bytes } else { 0 },
              abs(fit$p.value / expected - 1) < 1e-10)
    sizes[[length(sizes) + 1L]] <- data.frame(
      name, n, scale, loss = m * m - observed, states, p = fit$p.value,
      expected, required = bytes, mib, storage = fit$storage, actual = fit$array_bytes)
  }
  stopifnot(bytes <= max(budgets) * 2^20)
  methods <- c(map = 0, array = max(budgets) * 2^20)
  # A pilot selects the number of calls for each timed batch.
  calls <- vapply(methods, function(budget) {
    k <- 1L
    repeat {
      cpu <- measure(y, z, budget, expected, k)$cpu
      if (cpu >= 0.01 || k >= 512L) {
        break
      }
      k <- 2L * k
    }
    as.integer(max(1, min(4096, ceiling(0.05 * k / max(cpu, 0.001)))))
  }, integer(1))
  for (trial in 1:6) {
    order <- if (trial %% 2 == 1) { names(methods) } else { rev(names(methods)) }
    for (method in order) {
      t <- measure(y, z, methods[[method]], expected, calls[[method]])
      times[[length(times) + 1L]] <- data.frame(name, trial, method, t)
    }
  }
  cat("timed", name, "states", states, "\n")
}
write.csv(do.call(rbind, sizes), file.path(directory, "budgets.csv"), row.names = FALSE)
write.csv(do.call(rbind, times), file.path(directory, "storage.csv"), row.names = FALSE)
cat("finished\n")
