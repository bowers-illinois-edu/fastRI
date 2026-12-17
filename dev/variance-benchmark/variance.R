# This is a researcher's R callback. It only receives one assignment.
difference <- function(y, z) {
  var(y[z == 1L]) - var(y[z == 0L])
}

# Specific to the integer outcomes and arm sizes in this study. Check
# every classification independently before reporting a measurement.
classify <- function(values, observed) {
  delta <- values - observed
  ifelse(abs(delta) <= 1e-13, 0, sign(delta))
}

# Labels and whole tests follow the same batch sequence. Keep one
# statistic per draw for verification, never the full assignment matrix.
consume <- function(draw, y, z, B, statistic) {
  seen <- 0L
  score <- !is.null(statistic)
  if (score) {
    observed <- statistic(y, z)
    values <- numeric(B)
  }
  repeat {
    batch <- draw()
    if (is.null(batch)) {
      break
    }
    k <- ncol(batch)
    if (score) {
      for (j in seq_len(k)) {
        values[seen + j] <- statistic(y, batch[, j])
      }
    }
    seen <- seen + k
    batch <- NULL
  }
  stopifnot(seen == B)
  if (!score) {
    return(list(draws = seen))
  }
  signs <- classify(values, observed)
  hits <- sum(signs >= 0)
  list(draws = seen, values = values, observed = observed, ties = sum(signs == 0),
       hits = hits, p = (1 + hits) / (1 + B))
}

# For an arm of size m, m * sum(y^2) - sum(y)^2 is m*(m-1) times
# the sample variance. Clear both fixed denominators before comparing.
# Convert counts to doubles before multiplying to avoid integer overflow.
exact_signs <- function(y, z, labels) {
  m <- as.double(sum(z))
  k <- length(y) - m
  stopifnot(m >= 2, k >= 2, all(y %in% -2:2), 8 * (m * k)^2 < 2^53)
  totals <- cbind(y, y^2)
  treated <- crossprod(labels, totals)
  observed <- crossprod(z, totals)
  all_y <- sum(y)
  all_sq <- sum(y^2)
  numerator <- function(a) {
    t <- m * a[, 2] - a[, 1]^2
    c <- k * (all_sq - a[, 2]) - (all_y - a[, 1])^2
    t * (k * (k - 1)) - c * (m * (m - 1))
  }
  unname(sign(numerator(treated) - numerator(observed)))
}

verify_replay <- function(draw, y, z, result, block = NULL) {
  signs <- classify(result$values, result$observed)
  seen <- 0L
  if (!is.null(block)) {
    counts <- as.numeric(tapply(z, block, sum))
  }
  repeat {
    a <- draw()
    if (is.null(a)) {
      break
    }
    stopifnot(all(a == 0L | a == 1L))
    if (is.null(block)) {
      stopifnot(all(colSums(a) == sum(z)))
    } else {
      stopifnot(all(rowsum(a, block) == counts))
    }
    exact <- exact_signs(y, z, a)
    stopifnot(all(signs[seen + seq_len(ncol(a))] == exact))
    seen <- seen + ncol(a)
  }
  stopifnot(seen == result$draws, seen == length(signs),
            result$hits == sum(signs >= 0), result$ties == sum(signs == 0))
  seen
}
