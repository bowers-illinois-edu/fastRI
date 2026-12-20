## saddlepoint.R --- Lugannani-Rice inversion of a fastperm_cgf into a tail
## probability. This is Tier 1: closed-form, no re-randomization.
##
## Given the exact permutation CGF (cgf-stratified.R), solve the saddlepoint
## equation K'(theta_hat) = t and apply the Lugannani-Rice formula. We evaluate
## the small side of the distribution in log space (Mills-ratio form) so deep
## tail probabilities -- far smaller than any feasible Monte-Carlo resolution --
## stay accurate, and obtain the large side by complement.

## solve K'(theta_hat) = t; K is convex so K' is increasing and the root is
## unique for t strictly inside the support. At an extreme no finite
## solution exists, so saddlepoint_tail() handles both endpoints first.
.solve_saddle <- function(cg, t) {
  mu0 <- cg$mean
  if (abs(t - mu0) < 1e-9) { return(0) }

  # The mean increases with the tilt. Widely different score gaps
  # can require very large tilts in either direction. Only start
  # interpolation once the two ends enclose the target mean.
  d1 <- cg$d1
  gap <- function(theta) {
    value <- d1(theta) - t
    if (!is.finite(value)) {
      stop("Nonfinite mean in the saddlepoint search.", call. = FALSE)
    }
    value
  }
  # The log tail uses the difference between the log weight and
  # the log moment generating function. Allow 1e-6 for rounding
  # in the centered log weight, one tenth of the relative tolerance
  # in the mixed-scale tests. This estimates only one source of error.
  check_precision <- function(theta) {
    if (abs(theta * (t - mu0)) * .Machine$double.eps > 1e-6) {
      stop("Insufficient precision to locate the saddlepoint.", call. = FALSE)
    }
  }
  direction <- sign(t - mu0)
  edge <- direction
  at_edge <- gap(edge)
  while (direction * at_edge < 0) {
    check_precision(edge)
    edge <- 2 * edge
    at_edge <- gap(edge)
  }
  # Just beyond the central calculation, small errors in the root
  # are amplified by the two reciprocals in the tail correction.
  tol <- if (isTRUE(cg$centered_units)) { 1e-13 } else { 1e-10 }
  root <- stats::uniroot(gap, c(0, edge), tol = tol, check.conv = TRUE)$root
  # The final doubling may overshoot a usable root. Conversely, the
  # mean may round to the target before the tail can be resolved.
  check_precision(root)
  root
}

## log P(T >= t) for t >= mu (the small upper tail), Lugannani-Rice in Mills-ratio
## form so it never underflows. Near theta_hat = 0 fall back to the normal tail.
.lr_upper_log <- function(cg, t) {
  th <- .solve_saddle(cg, t)
  if (abs(th) < 1e-6)
    return(stats::pnorm((t - cg$mean) / sqrt(cg$d2(0)), lower.tail = FALSE, log.p = TRUE))
  if (isTRUE(cg$centered_units) && abs(th) <= 0.01) {
    return(.central_lr_log(cg, th))
  }
  w <- sign(th) * sqrt(2 * (th * t - cg$cgf(th))); u <- th * sqrt(cg$d2(th))
  R <- exp(stats::pnorm(w, lower.tail = FALSE, log.p = TRUE) - stats::dnorm(w, log = TRUE))
  .checked_lr_log(stats::dnorm(w, log = TRUE), R + 1 / u - 1 / w)   # tail = phi(w)[R + 1/u - 1/w]
}

## log P(T <= t) for t <= mu (the small lower tail), the reflected Mills form
.lr_lower_log <- function(cg, t) {
  th <- .solve_saddle(cg, t)
  if (abs(th) < 1e-6)
    return(stats::pnorm((t - cg$mean) / sqrt(cg$d2(0)), lower.tail = TRUE, log.p = TRUE))
  if (isTRUE(cg$centered_units) && abs(th) <= 0.01) {
    return(.central_lr_log(cg, th))
  }
  w <- sign(th) * sqrt(2 * (th * t - cg$cgf(th))); u <- th * sqrt(cg$d2(th))
  M <- exp(stats::pnorm(w, log.p = TRUE) - stats::dnorm(w, log = TRUE))  # Phi(w)/phi(w)
  .checked_lr_log(stats::dnorm(w, log = TRUE), M + 1 / w - 1 / u)   # tail = phi(w)[M + 1/w - 1/u]
}

#' Saddlepoint tail probability of a linear statistic
#'
#' Computes `P(T >= t)` (default) or `P(T <= t)`. At the minimum and
#' maximum possible sums, fastRI counts all assignments that attain
#' the extreme, including ties. Both tails equal one for a constant sum.
#' Outside the range the probability is zero or one. For thresholds
#' strictly inside the range, fastRI uses the Lugannani-Rice saddlepoint
#' approximation with a normal approximation very near the mean.
#' If fastRI cannot locate the saddlepoint or the Lugannani-Rice
#' calculation gives an invalid probability, fastRI reports an error.
#' For very small probabilities use
#' `log.p = TRUE`.
#'
#' If distinct extremes both round to `t`, fastRI reports a precision
#' error. For a one-sided test at an observed extreme, [fastperm_spa_linear()]
#' can identify the extreme using the treatment labels.
#'
#' @param cgf a `fastperm_cgf` object from [fastperm_linear_cgf()].
#' @param t the value at which to evaluate the tail.
#' @param lower.tail if `FALSE` (default) return `P(T >= t)`; if `TRUE`, `P(T <= t)`.
#' @param log.p if `TRUE`, return the natural log of the probability.
#' @return a probability in `[0, 1]` (or its log if `log.p = TRUE`).
#' @examples
#' cg <- fastperm_linear_cgf(c(1, 2, 3, 4), c(0, 1, 0, 1), rep(1, 4))
#' saddlepoint_tail(cg, 6)              # P(T >= 6)
#' @export
saddlepoint_tail <- function(cgf, t, lower.tail = FALSE, log.p = FALSE) {
  cg <- cgf
  if (!inherits(cg, "fastperm_cgf")) {
    stop("`cgf` must be a fastperm_cgf object from fastperm_linear_cgf().", call. = FALSE)
  }

  # A numeric threshold alone cannot identify which extreme the caller
  # meant. For older objects without the indicators, use the variance.
  if (t == cg$supmin && t == cg$supmax) {
    constant <- if (is.null(cg$observed_min)) {
      cg$variance == 0
    } else {
      cg$observed_min && cg$observed_max
    }
    if (!constant) {
      stop("Insufficient precision: the minimum and maximum both round to the threshold.",
           call. = FALSE)
    }
  }

  # Include equality in both tails. If the sum is constant, both
  # inequalities hold with probability one at its only possible value.
  if ((!lower.tail && t > cg$supmax) || (lower.tail && t < cg$supmin)) {
    lp <- -Inf
  } else if ((!lower.tail && t <= cg$supmin) || (lower.tail && t >= cg$supmax)) {
    lp <- 0
  } else if (t == cg$supmin || t == cg$supmax) {
    lp <- if (lower.tail) { cg$log_p_min } else { cg$log_p_max }
    if (is.null(lp)) {
      stop("Rebuild `cgf` with fastperm_linear_cgf() to compute exact tails at the extremes.",
           call. = FALSE)
    }
  } else {
    # Check the support in the caller's units first. Rescaling a
    # threshold just outside the support could round it to an endpoint.
    # Previously saved objects have no separate scaled calculation.
    if (!is.null(cg$scaled)) {
      t <- (t - cg$mean) / cg$unit
      cg <- cg$scaled
      cg$centered_units <- TRUE
    }
    lp <- .interior_log_tail(cg, t, lower.tail)
  }
  if (log.p) { lp } else { exp(lp) }
}

# In either coordinate system compute the small tail directly.
# The requested tail can be its complement.
.interior_log_tail <- function(cg, t, lower) {
  if (lower) {
    if (t <= cg$mean) { return(.lr_lower_log(cg, t)) }
    return(log1p(-exp(.lr_upper_log(cg, t))))
  }
  if (t >= cg$mean) { return(.lr_upper_log(cg, t)) }
  log1p(-exp(.lr_lower_log(cg, t)))
}
