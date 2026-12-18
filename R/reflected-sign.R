# The sign of sum(score * weight / size) decides whether the reflected
# threshold reaches an extreme. If ordinary arithmetic cannot separate
# that sum from zero, compare the stored binary scores as integers with
# a common denominator. Only this comparison needs the extra precision.

# Each entry is a signed digit, least significant first. Keep its
# magnitude below 2^16 so a product with a 32-bit count fits in the
# 53 bits R stores exactly. The highest nonzero digit gives the sign.
.carry_digits <- function(x) {
  base <- 2^16
  while (any(abs(x) >= base)) {
    carry <- trunc(x / base)
    x <- x - carry * base
    x <- c(x, 0) + c(0, carry)
  }
  x
}

# Split a nonzero score into at most five base-2^16 digits. Powers
# of two shift the digits without rounding. The lowest bin starts at
# 2^-1088 so even the smallest positive R double fits. Accumulating
# at most 2^31 such digits per bin takes at most 47 bits.
.score_digits <- function(x) {
  bin <- pmax(-64, pmin(63, floor(log2(abs(x)) / 16)))
  rest <- x / 2^(16 * bin)
  out <- numeric(132)
  position <- unique(bin) + 69
  for (i in 0:4) {
    digit <- trunc(rest)
    out[position - i] <- out[position - i] +
      as.numeric(rowsum(digit, bin, reorder = FALSE))
    rest <- (rest - digit) * 2^16
  }
  .carry_digits(out)
}

.add_digits <- function(a, b) {
  n <- max(length(a), length(b))
  .carry_digits(c(a, numeric(n - length(a))) + c(b, numeric(n - length(b))))
}

.reflected_sign <- function(score, weight, size) {
  use <- which(weight != 0 & score != 0)
  if (!length(use)) { return(0) }
  terms <- score[use] * weight[use] / size[use]
  gap <- sum(terms)
  # Allow for rounding in each product, division and addition. This
  # bound selects the arithmetic only. We never declare a tie by size.
  bound <- (length(terms) + 4) * .Machine$double.eps * sum(abs(terms))
  if (is.finite(gap) && abs(gap) > max(bound, .Machine$double.xmin)) {
    return(sign(gap))
  }

  # Combine equal denominators before multiplying by the other
  # distinct block sizes. Repeated pairs do not grow the denominator.
  sizes <- unique(size[use])
  total <- 0
  for (rows in split(use, size[use])) {
    numerator <- 0
    for (ix in split(rows, weight[rows])) {
      digits <- .score_digits(score[ix])
      product <- .carry_digits(digits * weight[ix[1]])
      numerator <- .add_digits(numerator, product)
    }
    for (other in sizes[sizes != size[rows[1]]]) {
      numerator <- .carry_digits(numerator * other)
    }
    total <- .add_digits(total, numerator)
  }
  nonzero <- which(total != 0)
  if (!length(nonzero)) { return(0) }
  sign(total[max(nonzero)])
}
