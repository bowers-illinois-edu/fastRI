## cgf-stratified.R --- exact cumulant generating function (CGF) of a linear
## statistic under the within-stratum permutation null. This is the Tier-1
## saddlepoint input.
##
## For a linear statistic T = sum_i z_i c_i referred to the permutation null that
## fixes each stratum's treated count, the contribution of stratum b is the sum
## of the scores over a uniformly chosen m_b-subset of the stratum. Its moment
## generating function is the elementary symmetric polynomial of the tilted
## weights exp(theta c_i), normalised by choose(n_b, m_b); strata are independent,
## so the log-MGFs add. We build the exact CGF K(theta) = sum_b log M_b(theta),
## together with the design's exact mean, variance, and support. The saddlepoint
## inversion in saddlepoint.R turns this into a tail p-value with no
## re-randomization. The mean and variance returned here are the exact
## finite-population (Strasser-Weber) permutation moments, and K'(0), K''(0)
## reproduce them; the saddlepoint's accuracy beyond the normal approximation
## comes from the higher cumulants the full CGF carries.

## stable log(exp(a) + exp(b)), vectorised
.logaddexp <- function(a, b) {
  hi <- pmax(a, b); lo <- pmin(a, b)
  res <- hi + log1p(exp(lo - hi))
  inf <- is.infinite(hi)                     # both -Inf -> -Inf; +Inf -> +Inf
  res[inf] <- hi[inf]
  res
}

## log of the degree-m elementary symmetric polynomial of the weights exp(x),
## via the O(n*m) dynamic-programming recursion in log space (the weights span
## many orders of magnitude at the saddlepoint, so we never form them directly).
## log e_k lives at index k+1; processing one unit updates indices high-to-low.
.log_esym <- function(x, m) {
  logp <- c(0, rep(-Inf, m))                 # log e_0 = 0
  for (xi in x) logp[2:(m + 1)] <- .logaddexp(logp[2:(m + 1)], xi + logp[1:m])
  logp[m + 1]
}

# Only the units tied at the cutoff leave a choice. For example, to
# maximize the sum we must treat everyone strictly above the cutoff.
# Count ways to fill the remaining places without enumerating subsets.
.linear_endpoints <- function(score, treatment, idx, mb) {
  # An assignment attains a global extreme only if it does so in every
  # stratum. Keep that fact even when R rounds different totals alike.
  observed_min <- observed_max <- TRUE
  low <- high <- as.logical(treatment)
  log_min <- log_max <- numeric(length(idx))
  for (b in seq_along(idx)) {
    ix <- idx[[b]]
    n <- length(ix)
    m <- mb[b]
    if (m == 0 || m == n) {
      next
    }

    x <- score[ix]
    ranked <- order(x)
    bottom <- x[ranked[m]]
    top <- x[ranked[n - m + 1]]
    log_total <- lchoose(n, m)
    log_min[b] <- lchoose(sum(x == bottom), m - sum(x < bottom)) - log_total
    log_max[b] <- lchoose(sum(x == top), m - sum(x > top)) - log_total

    # Keep the observed rows whenever they already attain an extreme,
    # including ties. Sum once in input order as in fastperm_spa_linear().
    # Adding rounded stratum totals can put the observation outside
    # the computed range even with scores like 0.1, 0.2 and 0.3.
    treated <- as.logical(treatment[ix])
    if (max(x[treated]) > min(x[!treated])) {
      observed_min <- FALSE
      low[ix] <- FALSE
      low[ix[ranked[seq_len(m)]]] <- TRUE
    }
    if (min(x[treated]) < max(x[!treated])) {
      observed_max <- FALSE
      high[ix] <- FALSE
      high[ix[ranked[n - seq_len(m) + 1]]] <- TRUE
    }
  }

  # Independent strata give a product. Add logs so even an extreme
  # attained by just one assignment in 2^1100 has a finite log probability.
  list(supmin = sum(score[low]), supmax = sum(score[high]),
       log_p_min = sum(log_min), log_p_max = sum(log_max),
       observed_min = observed_min, observed_max = observed_max)
}

#' Exact CGF of a linear statistic under the within-stratum permutation null
#'
#' Builds the cumulant generating function of the linear statistic
#' `T = sum_i treatment_i * score_i` referred to the permutation null that holds
#' each stratum's treated count fixed (a simple random sample of treated units
#' within each stratum). The returned object carries the exact permutation mean,
#' variance, and support of `T`, plus closures for `K(theta)` and its first two
#' derivatives, which [saddlepoint_tail()] inverts into a tail probability.
#'
#' @param score numeric vector of per-unit scores `c_i` (for a centred
#'   representation, the within-stratum-centred values).
#' @param treatment 0/1 vector; its per-stratum sums give the treated counts that
#'   define the permutation null.
#' @param strata factor or vector of stratum labels, the same length as `score`.
#' @return an object of class `fastperm_cgf`: a list with `cgf`, `d1`, `d2`
#'   (closures in `theta`), and the scalars `mean`, `variance`, `supmin`,
#'   `supmax`, `log_p_min` and `log_p_max`. The last two give the natural
#'   logs of the probabilities of attaining the minimum and maximum.
#'   We count all choices tied at each cutoff using the supplied scores.
#'   Two logical values, `observed_min` and `observed_max`, indicate whether
#'   the observed assignment attains each extreme. Both are true if the
#'   treated sum is constant over all assignments.
#' @examples
#' score <- c(1, 2, 3, 4)
#' cg <- fastperm_linear_cgf(score, c(0, 1, 0, 1), rep(1, 4))
#' cg$mean
#' @export
fastperm_linear_cgf <- function(score, treatment, strata) {
  score <- as.numeric(score)
  treatment <- as.numeric(treatment)
  n <- length(score)
  if (length(treatment) != n || length(strata) != n) {
    stop("`score`, `treatment`, and `strata` must describe the same units.",
         call. = FALSE)
  }

  idx <- assignment_blocks(treatment, strata)
  ## unname so the accumulated scalars (mean, variance, support, CGF) do not
  ## inherit stratum labels from the split
  mb  <- unname(vapply(idx, function(ix) { sum(treatment[ix]) }, numeric(1)))
  nb  <- unname(lengths(idx))

  endpoints <- .linear_endpoints(score, treatment, idx, mb)
  mean0 <- 0
  var0 <- 0
  for (b in seq_along(idx)) {
    ix <- idx[[b]]; c <- score[ix]; m <- mb[b]; nbb <- nb[b]
    mean0 <- mean0 + (m / nbb) * sum(c)
    if (nbb > 1 && m > 0 && m < nbb) {
      w <- m * (nbb - m) / (nbb * (nbb - 1))      # finite-population factor
      var0 <- var0 + w * sum((c - mean(c))^2)
    }
  }

  ## K(theta) = sum_b log M_b(theta). A stratum with m in {0, n_b} contributes a
  ## deterministic amount; the rest use the elementary-symmetric MGF.
  cgf <- function(theta) {
    acc <- 0
    for (b in seq_along(idx)) {
      ix <- idx[[b]]; m <- mb[b]; nbb <- nb[b]
      if (m == 0L) next
      if (m == nbb) { acc <- acc + theta * sum(score[ix]); next }
      acc <- acc + .log_esym(theta * score[ix], m) - lchoose(nbb, m)
    }
    acc
  }
  ## central differences; K is smooth and O(1), accurate well past the tail
  ## digits the saddlepoint needs (checked against the closed-form moments)
  h <- 1e-3
  d1 <- function(theta) (cgf(theta + h) - cgf(theta - h)) / (2 * h)
  d2 <- function(theta) (cgf(theta + h) - 2 * cgf(theta) + cgf(theta - h)) / h^2

  moments <- list(cgf = cgf, d1 = d1, d2 = d2, mean = mean0, variance = var0)
  structure(c(moments, endpoints), class = "fastperm_cgf")
}

#' @export
print.fastperm_cgf <- function(x, ...) {
  cat("<fastperm_cgf> linear statistic under within-stratum permutation\n")
  cat(sprintf("  mean %.4g, sd %.4g, support [%.4g, %.4g]\n",
              x$mean, sqrt(x$variance), x$supmin, x$supmax))
  invisible(x)
}
