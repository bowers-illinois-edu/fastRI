## spa-linear.R --- user-facing saddlepoint p-value for a linear statistic on a
## stratified (within-stratum permutation) design.
##
## This is the convenience that callers (including riposte) use: give the scores,
## the observed treatment, and the strata, and get back the saddlepoint
## permutation p-value for the linear statistic T = sum_i z_i score_i, without
## drawing a single re-randomization. It builds the CGF, evaluates the observed
## statistic, and inverts the requested tail. The two-sided p-value is taken
## about the permutation mean, the continuous-saddlepoint analogue of a two-sided
## permutation p-value.

#' Saddlepoint permutation p-value for a linear statistic
#'
#' Computes the within-stratum permutation p-value of the linear statistic
#' `T = sum_i treatment_i * score_i` with each stratum's treated count
#' fixed. For one-sided tests at the smallest or largest possible sum,
#' fastRI computes the exact probability, including ties. For interior
#' thresholds it uses the approximation in [saddlepoint_tail()].
#' If the Lugannani-Rice calculation gives an invalid probability,
#' fastRI reports an error. In a two-sided test this can happen
#' in either tail, even when the observed sum is an extreme.
#'
#' For a two-sided test we keep the observed sum and reflect its
#' distance from the permutation mean into the other tail. When
#' rounding could change whether the opposite extreme ties, we
#' compare the scores as stored by R using integer arithmetic.
#' If we cannot distinguish an interior threshold from an extreme
#' after centering, we report a precision error.
#'
#' For a one-sided test, fastRI identifies an observed extreme by comparing
#' treated and control scores within each stratum. This works even when R
#' stores the smallest and largest sums as the same number. If an interior
#' observation rounds to an extreme, fastRI reports a precision error.
#'
#' @inheritParams fastperm_linear_cgf
#' @param alternative `"two.sided"` (default), `"greater"` (`P(T >= t_obs)`), or
#'   `"less"` (`P(T <= t_obs)`).
#' @return a list with `p.value`, the observed `statistic`, the permutation
#'   `mean` and `sd`, the `alternative`, and the underlying `cgf` object.
#' @examples
#' score <- c(1, 2, 3, 4)
#' fastperm_spa_linear(score, c(0, 1, 0, 1), rep(1, 4), alternative = "greater")$p.value
#' # Two of the six assignments attain the maximum sum of 5.
#' fastperm_spa_linear(c(1, 2, 2, 3), c(0, 1, 0, 1), rep(1, 4), "greater")$p.value
#' @export
fastperm_spa_linear <- function(score, treatment, strata,
                                alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  cg <- fastperm_linear_cgf(score, treatment, strata)
  t_obs <- sum(as.numeric(treatment) * as.numeric(score))

  # At an observed extreme the labels identify the event even if the
  # totals have lost the difference. The opposite tail includes everyone.
  if (cg$observed_min && cg$observed_max) {
    p <- 1
  } else if (alternative == "greater" && cg$observed_max) {
    p <- exp(cg$log_p_max)
  } else if (alternative == "less" && cg$observed_min) {
    p <- exp(cg$log_p_min)
  } else if (alternative != "two.sided" && (cg$observed_min || cg$observed_max)) {
    p <- 1
  } else if ((!cg$observed_min && t_obs <= cg$supmin) ||
             (!cg$observed_max && t_obs >= cg$supmax)) {
    stop("Insufficient precision to distinguish the observed sum from an extreme.",
         call. = FALSE)
  } else if (alternative == "two.sided") {
    # The observed threshold is known. Reconstructing it from the
    # mean and distance can move it just outside the attainable range.
    lower <- cg$observed_min || (!cg$observed_max && cg$scaled$observed <= 0)
    if (cg$observed_min) {
      observed <- exp(cg$log_p_min)
    } else if (cg$observed_max) {
      observed <- exp(cg$log_p_max)
    } else {
      observed <- .centered_tail(cg$scaled, cg$scaled$observed, lower)
    }
    opposite <- .reflected_tail(cg, lower, as.numeric(score),
                                as.numeric(treatment), strata)
    p <- min(1, observed + opposite)
  } else {
    p <- saddlepoint_tail(cg, t_obs, lower.tail = alternative == "less")
  }
  list(p.value = p, statistic = t_obs, mean = cg$mean, sd = sqrt(cg$variance),
       alternative = alternative, cgf = cg)
}

.centered_tail <- function(scaled, t, lower) {
  # The labels or the exact comparison already established that the
  # threshold is interior. Do not let rounding replace it by an atom.
  if (t <= scaled$supmin || t >= scaled$supmax) {
    stop("Insufficient precision to distinguish an interior threshold from an extreme.",
         call. = FALSE)
  }
  scaled$centered_units <- TRUE
  if (lower) { exp(.lr_lower_log(scaled, t)) } else { exp(.lr_upper_log(scaled, t)) }
}

.reflected_tail <- function(cg, lower, score, treatment, strata) {
  # Compare the opposite extreme E with 2 * mean - observed.
  # Combine coefficients before multiplying by the scores. In a
  # stratum with m of n treated, each coefficient in
  # E + observed - 2 * mean is (n * (extreme_i + z_i) - 2 * m) / n.
  # This cancels paired complements without a tolerance that would
  # turn distinct scores into ties.
  blocks <- assignment_blocks(treatment, strata)
  weights <- sizes <- numeric(length(score))
  for (b in seq_along(blocks)) {
    ix <- blocks[[b]]
    z <- treatment[ix]
    m <- sum(z)
    n <- length(ix)
    if (m == 0 || m == n) { next }
    if (2 * m == n && (cg$observed_min || cg$observed_max)) { next }
    x <- score[ix]
    # Prefer controls at a tied cutoff so complementary choices cancel.
    ranking <- order(if (lower) { -x } else { x }, z)
    extreme <- numeric(n)
    extreme[ranking[seq_len(m)]] <- 1
    weights[ix] <- n * (extreme + z) - 2 * m
    sizes[ix] <- n
  }
  difference <- .reflected_sign(score, weights, sizes)
  if (difference == 0) {
    return(exp(if (lower) { cg$log_p_max } else { cg$log_p_min }))
  }
  if ((lower && difference < 0) || (!lower && difference > 0)) {
    return(0)
  }
  .centered_tail(cg$scaled, -cg$scaled$observed, !lower)
}
