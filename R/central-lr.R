# At small nonzero tilts the two reciprocals in the tail formula
# nearly cancel. For the solution h of K'(h) = t, integration gives
#   w^2 / h^2 = integral from 0 to 1 of 2s K''(s h) ds = A,
#   u^2 / h^2 = K''(h) = B.
# Integrate the difference from B directly with three-point
# Gauss-Legendre quadrature. The same expression gives the lower
# tail after reflecting a negative h. Use only with scaled scores.
.central_lr_log <- function(cg, h) {
  s <- (1 + c(-1, 0, 1) * sqrt(3/5)) / 2
  weights <- c(5, 8, 5) / 18
  B <- cg$d2(h)
  change <- vapply(s, function(node) { cg$d2(node * h) - B }, numeric(1))
  difference <- sum(2 * s * weights * change)
  a <- sqrt(B + difference)
  b <- sqrt(B)
  w <- abs(h) * a
  correction <- (difference / abs(h)) / (a * b * (a + b))
  density <- stats::dnorm(w, log = TRUE)
  ratio <- exp(stats::pnorm(w, lower.tail = FALSE, log.p = TRUE) - density)
  .checked_lr_log(density, ratio + correction, central = TRUE)
}

# Even an accurately evaluated approximation can be outside [0,1].
# Reject before taking a logarithm, computing a complement or adding
# a reflected tail. Never truncate an invalid result to a probability.
.checked_lr_log <- function(density, factor, central = FALSE) {
  message <- if (central) {
    "Saddlepoint approximation failed near the mean."
  } else {
    "Saddlepoint approximation failed outside the central interval."
  }
  if (!is.finite(factor) || factor <= 0) { stop(message, call. = FALSE) }
  lp <- density + log(factor)
  if (!is.finite(lp) || lp > 0) { stop(message, call. = FALSE) }
  lp
}
