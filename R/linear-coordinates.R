# An offset multiplied by the treated count can round before a
# second stratum cancels it. For example R rounds 3 * (2^52 + 1)
# to 3 * 2^52 + 4. Combine the low parts with the small differences
# before restoring the large parts, even when all offsets agree.
.linear_weighted_sum <- function(x, counts) {
  if (!length(x)) { return(0) }
  peak <- max(abs(x))
  if (peak == 0) { return(0) }
  # A fixed stratum may be much larger than the random strata.
  if (peak > 2^990) {
    return(.linear_weighted_sum(x / 2^34, counts) * 2^34)
  }
  # Leave room for up to 2^31 terms. The leading parts are integer
  # multiples of one power of two, so their weighted sum is exact.
  step <- 2^max(-1074, floor(log2(peak)) - 20)
  high <- round(x / step) * step
  sum(counts * high) + sum(counts * (x - high))
}

# Subtract a nearby score before taking a mean when the scores
# share a large offset. For numbers of the same sign within a
# factor of two the subtraction is exact in binary arithmetic.
.linear_coordinates <- function(score, idx, mb, nb) {
  active <- which(mb > 0 & mb < nb)
  fixed <- score[unlist(idx[mb == nb], use.names = FALSE)]
  centered <- numeric(length(score))

  # Only the varying strata can set the scale. Near the limits of
  # R's range, subtracting the mean can overflow, or half a tiny
  # score can round to zero. Change units before centering.
  peak <- max(0, abs(score[unlist(idx[active], use.names = FALSE)]))
  scale <- 1
  if (peak > 2^990) { scale <- 2^34 }
  if (peak > 0 && peak < 2^-960) { scale <- 2^-64 }

  offsets <- means <- numeric(length(idx))
  for (b in active) {
    rows <- idx[[b]]
    x <- score[rows] / scale
    lo <- min(x)
    hi <- max(x)
    if (lo > 0 && lo >= hi / 2) {
      offsets[b] <- lo
    } else if (hi < 0 && hi <= lo / 2) {
      offsets[b] <- hi
    }
    if (offsets[b] != 0) { x <- x - offsets[b] }
    means[b] <- mean(x)
    centered[rows] <- x - means[b]
  }

  # A fixed treated score contributes once. Keep it separate until
  # the final sum so that large fixed and random offsets can cancel.
  parts <- c(offsets[active], means[active])
  counts <- rep(mb[active], 2)
  if (scale < 1) {
    # Restore tiny contributions only after accumulating them.
    parts <- .linear_weighted_sum(parts, counts) * scale
    counts <- 1
    scale_mean <- 1
  } else {
    scale_mean <- scale
  }
  if (length(fixed)) {
    parts <- c(parts, fixed / scale_mean)
    counts <- c(counts, rep(1, length(fixed)))
  }
  mean0 <- .linear_weighted_sum(parts, counts) * scale_mean

  # Use a representable unit even when the largest deviation is
  # outside R's range. Never form that deviation in original units.
  largest <- max(abs(centered))
  unit <- if (largest == 0) { 1 } else {
    max(2^-1074, min(.Machine$double.xmax, largest * scale))
  }
  list(mean = mean0, centered = centered / (unit / scale), unit = unit)
}

.linear_sd <- function(cg) {
  # Older saved CGFs do not contain the scaled calculation.
  if (is.null(cg$scaled)) { return(sqrt(cg$variance)) }
  sqrt(cg$scaled$variance) * cg$unit
}
