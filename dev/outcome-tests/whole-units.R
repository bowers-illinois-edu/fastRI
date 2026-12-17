# For measurements recorded to a known number of decimal places.
# Convert once before summing. Both the observed and permuted sums
# must use this same vector. The returned numbers are in the new units.
whole_units <- function(y, digits) {
  if (!is.numeric(y) || is.object(y) || !is.null(dim(y)) ||
      !length(y) || any(!is.finite(y))) {
    stop("Supply the recorded outcomes as a finite numeric vector.")
  }
  # 10^d = 2^d * 5^d. Through d = 22 the odd factor fits in 53 bits.
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0 || digits > 22 || digits != floor(digits)) {
    stop("Supply the number of recorded decimal places as a whole number from 0 to 22.")
  }
  scale <- 10^digits
  # For example, R can store 100 * 0.29 slightly below 29. Round only
  # to propose a whole number, then check against the original input.
  units <- round(y * scale)
  if (any(!is.finite(units)) || any(abs(units) >= 2^53)) {
    stop("An outcome is too large to convert safely at this precision.")
  }
  if (any(units / scale != y)) {
    stop("Converting back changes an outcome. Check the recorded decimal places.")
  }
  # With large outcomes R can store two adjacent measurements as the
  # same number. The round trip alone cannot distinguish those cases.
  if (any((units - 1) / scale == y | (units + 1) / scale == y)) {
    stop("R cannot distinguish adjacent measurements at this precision.")
  }
  # Every partial treated sum lies between the sum of all negatives
  # and the sum of all positives. Checking the total can hide cancellation.
  if (sum(units[units > 0]) >= 2^53 || sum(units[units < 0]) <= -2^53) {
    stop("Cannot guarantee exact treated sums at this precision.")
  }
  units
}
