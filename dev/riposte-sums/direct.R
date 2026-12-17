# Experimental adapter. riposte supplies one vector of exact centered
# scores per representation. fastRI samples one assignment for all parts
# of all scores. No tolerance enters the comparison.

common_denominator <- function(d) {
  # Pairwise reduction avoids a separate R call for every unit.
  while (length(d) > 1L) {
    left <- seq.int(1L, length(d), by = 2L)
    right <- pmin(left + 1L, length(d))
    d <- gmp::lcm.bigz(d[left], d[right])
  }
  d
}

integer_scores <- function(x, denominator) {
  d <- gmp::denominator(x)
  gmp::numerator(x) * (denominator %/% d)
}

prepare_parts <- function(scores, treated) {
  stopifnot(length(scores) > 0L, !is.null(names(scores)),
            all(vapply(scores, gmp::is.bigq, logical(1))),
            all(lengths(scores) == length(treated)), all(treated %in% 0:1))
  # Each digit has magnitude below base. With m treated the sum of
  # absolute digits is strictly below m * base <= 2^53.
  bits <- 53L - ceiling(log2(max(1, sum(treated))))
  base <- gmp::as.bigz(2)^bits
  denominators <- lapply(scores, function(x) {
    common_denominator(gmp::denominator(x))
  })
  digits <- Map(function(x, denominator) {
    scaled <- integer_scores(x, denominator)
    signs <- 1 - 2 * as.integer(scaled < 0)
    magnitude <- abs(scaled)
    width <- ceiling(max(gmp::sizeinbase(magnitude, 2)) / bits)
    parts <- matrix(0, length(x), width)
    for (j in seq_len(width)) {
      parts[, j] <- signs * as.numeric(magnitude %% base)
      magnitude <- magnitude %/% base
    }
    parts
  }, scores, denominators)
  widths <- vapply(digits, ncol, integer(1))
  list(parts = do.call(cbind, unname(digits)), base = base,
       widths = widths, denominators = denominators)
}

restore_numerators <- function(plan, sums) {
  # A signed column sum can exceed the base. Multiply and add in
  # arbitrary precision so carries and cancellations are exact.
  last <- cumsum(plan$widths)
  Map(function(end, width) {
    total <- gmp::as.bigz(sums[, end])
    for (i in seq_len(width - 1L)) {
      total <- total * plan$base + gmp::as.bigz(sums[, end - i])
    }
    total
  }, last, plan$widths)
}

restore_sums <- function(plan, sums) {
  Map(gmp::as.bigq, restore_numerators(plan, sums), plan$denominators)
}

direct_exact_sums <- function(scores, z, block, B) {
  plan <- prepare_parts(scores, z)
  simulated <- fastRI:::sample_rank_sums(plan$parts, z, B, strata = block)
  # Keep random recurrences of the observed assignment, just as riposte
  # does. Its first row is the observed assignment itself.
  observed <- crossprod(z, plan$parts)
  restore_sums(plan, rbind(observed, simulated))
}

exact_shares <- function(sums, alternative, rule) {
  # Fractions from the independent checks can have reduced denominators.
  # The timed calculation already has the original integer totals.
  values <- lapply(sums, function(x) {
    integer_scores(x, common_denominator(gmp::denominator(x)))
  })
  integer_shares(values, alternative, rule)
}

integer_shares <- function(sums, alternative, rule) {
  stopifnot(rule %in% c("midp", "randomization"))
  weight <- if (rule == "midp") { 0.5 } else { 1 }
  n <- length(sums[[1]])
  result <- vapply(sums, function(values) {
    # A single positive denominator per score leaves its order intact,
    # including ties between the magnitudes of opposite signed sums.
    extreme <- switch(alternative, two.sided = abs(values), greater = values,
                      less = -values, stop("Unknown alternative"))
    # Subtract the minimum so all keys are nonnegative. Sort first by
    # digit count, then lexically. A double could lose a difference of one.
    key <- as.character(extreme - min(extreme))
    index <- order(nchar(key), key, method = "radix", decreasing = TRUE)
    tied <- rle(key[index])$lengths
    more <- cumsum(tied) - tied
    p <- numeric(n)
    p[index] <- rep((more + weight * tied) / n, tied)
    p
  }, numeric(n))
  matrix(result, nrow = n, dimnames = list(NULL, names(sums)))
}
