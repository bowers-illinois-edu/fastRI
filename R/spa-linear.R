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
#' thresholds it uses the saddlepoint approximation in [saddlepoint_tail()].
#' The two-sided test uses both tails at the observed distance from the
#' permutation mean. Either threshold can be interior.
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
    dev <- abs(t_obs - cg$mean)
    p <- min(1, saddlepoint_tail(cg, cg$mean + dev, lower.tail = FALSE) +
               saddlepoint_tail(cg, cg$mean - dev, lower.tail = TRUE))
  } else {
    p <- saddlepoint_tail(cg, t_obs, lower.tail = alternative == "less")
  }
  list(p.value = p, statistic = t_obs, mean = cg$mean, sd = sqrt(cg$variance),
       alternative = alternative, cgf = cg)
}
