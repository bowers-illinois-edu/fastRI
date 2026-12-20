#' Permutation p-value for an observed treated sum
#'
#' We hold the number treated fixed within each stratum and compute a
#' p-value for `T = sum(treatment * score)`. Both one-sided and two-sided
#' tests include ties. For a two-sided test we compare absolute distances
#' from the permutation mean.
#'
#' If treatment varies in just one stratum and that stratum has one
#' treated unit or one control, fastRI computes the exact p-value for
#' all three alternatives. Each unit in that stratum has the same chance
#' of being the only treated unit or the only control. The other strata
#' contribute the same amount to every treated sum.
#'
#' In other designs fastRI computes exact one-sided probabilities at
#' the smallest and largest possible sums. For interior thresholds
#' fastRI uses the approximation in [saddlepoint_tail()].
#' If fastRI cannot locate the saddlepoint or the Lugannani-Rice
#' calculation gives an invalid probability, fastRI reports an error.
#' In a two-sided test this can happen
#' in either tail, even when the observed sum is an extreme.
#'
#' For a two-sided test we keep the observed sum and reflect its
#' distance from the permutation mean into the other tail. When
#' rounding could change whether the opposite extreme ties, we
#' compare the scores as stored by R using integer arithmetic.
#' When approximating a tail, if we cannot distinguish an interior threshold from an extreme
#' after centering, we report a precision error.
#'
#' For a one-sided test, fastRI identifies an observed extreme by comparing
#' treated and control scores within each stratum. This works even when R
#' stores the smallest and largest sums as the same number. If we need an
#' approximation but the observation rounds to an extreme, fastRI reports
#' a precision error.
#'
#' We compute the standard deviation in scaled units before restoring
#' the original units. This lets us report a finite, positive standard
#' deviation even when the variance overflows or rounds to zero.
#'
#' @inheritParams fastperm_linear_cgf
#' @param alternative `"two.sided"` (default), `"greater"` (`P(T >= t_obs)`), or
#'   `"less"` (`P(T <= t_obs)`).
#' @return a list with `p.value`, the observed `statistic`, the permutation
#'   `mean` and `sd`, the `alternative`, and the underlying `cgf` object.
#' @examples
#' # With one treated unit, two of the three possible scores are at least 0.
#' fastperm_spa_linear(c(-1, 0, 1), c(0, 1, 0), rep(1, 3), "greater")$p.value
#' score <- c(1, 2, 3, 4)
#' fastperm_spa_linear(score, c(0, 1, 0, 1), rep(1, 4), alternative = "greater")$p.value
#' # Two of the six assignments attain the maximum sum of 5.
#' fastperm_spa_linear(c(1, 2, 2, 3), c(0, 1, 0, 1), rep(1, 4), "greater")$p.value
#' @export
fastperm_spa_linear <- function(score, treatment, strata,
                                alternative = c("two.sided", "greater", "less")) {
  alternative <- match.arg(alternative)
  score <- as.numeric(score)
  treatment <- as.numeric(treatment)
  setup <- .linear_setup(score, treatment, strata)
  cg <- setup$cgf
  t_obs <- sum(treatment * score)

  # Use the original scores before comparing any rounded totals.
  if (cg$observed_min && cg$observed_max) {
    p <- 1
  } else if (!is.null(setup$choice)) {
    i <- setup$choice
    p <- .one_choice_tail(score[i], treatment[i], alternative)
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
    opposite <- .reflected_tail(cg, lower, score, treatment, strata)
    p <- min(1, observed + opposite)
  } else {
    # A fixed contribution can erase the difference between the
    # observed sum and its mean. Sum the centered scores directly.
    p <- .centered_tail(cg$scaled, cg$scaled$observed, alternative == "less")
  }
  list(p.value = p, statistic = t_obs, mean = cg$mean, sd = .linear_sd(cg),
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
  exp(.interior_log_tail(scaled, t, lower))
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
