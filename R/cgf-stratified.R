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
       observed_min = observed_min, observed_max = observed_max,
       low = low, high = high)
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
#' The variance can exceed the range of R numbers or round to zero
#' even when R can store the standard deviation. Use the `sd` returned
#' by [fastperm_spa_linear()] in this case.
#'
#' We compute the derivatives as the mean and variance of the
#' treated sum when we weight each assignment by `exp(theta * T)`.
#' We report both derivatives in the original score units.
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
  .linear_setup(score, treatment, strata)$cgf
}

# Share the validated strata and treated counts with the observed
# test without changing the public CGF or regrouping the data.
.linear_setup <- function(score, treatment, strata) {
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
  coordinates <- .linear_coordinates(score, idx, mb, nb)
  mean0 <- coordinates$mean
  unit <- coordinates$unit
  x <- coordinates$centered
  scaled <- .scaled_linear_cgf(x, idx, mb, nb)
  # Multiplying by the unit twice avoids squaring a large unit
  # before multiplying by a scaled variance smaller than one.
  var0 <- (scaled$variance * unit) * unit
  # Keep the distances in centered units for the reflected tail.
  # A fixed block may otherwise obscure the entire varying range.
  scaled$observed <- sum(x[as.logical(treatment)])
  scaled$supmin <- sum(x[endpoints$low])
  scaled$supmax <- sum(x[endpoints$high])
  endpoints$low <- endpoints$high <- NULL

  # Keep the original log-sum for the public CGF. Adding the mean
  # back to a centered log-sum can erase a small log probability.
  cgf <- function(theta) {
    acc <- 0
    for (b in seq_along(idx)) {
      ix <- idx[[b]]
      if (mb[b] == 0) { next }
      if (mb[b] == nb[b]) {
        acc <- acc + theta * sum(score[ix])
      } else {
        acc <- acc + .log_esym(theta * score[ix], mb[b]) - lchoose(nb[b], mb[b])
      }
    }
    acc
  }
  d1 <- function(theta) {
    if (theta == 0) { return(mean0) }
    .tilted_moments(score, idx, mb, nb, theta)[1]
  }
  d2 <- function(theta) {
    if (theta == 0) { return(var0) }
    .tilted_moments(score, idx, mb, nb, theta)[2]
  }
  moments <- list(cgf = cgf, d1 = d1, d2 = d2, mean = mean0, variance = var0)
  internal <- list(unit = unit, scaled = scaled)
  cg <- structure(c(moments, endpoints, internal), class = "fastperm_cgf")

  # A block with equal scores can still have random assignments.
  # Determine eligibility from treatment counts alone.
  varying <- which(mb > 0 & mb < nb)
  choice <- NULL
  if (length(varying) == 1L &&
      (mb[varying] == 1 || nb[varying] - mb[varying] == 1)) {
    choice <- idx[[varying]]
  }
  list(cgf = cg, choice = choice)
}

# Resolve the registered symbol in this R session. A saved fit
# must not depend on the address in the session that created it.
.joint_tilt <- function(theta, x, groups, counts) {
  .Call(C_joint_tilt, as.double(theta), x, groups, counts)
}

# Fixed blocks contribute zero after centering. For each nonzero
# argument, compute the log moment generating function, mean and
# variance together. At zero use the exact design variance.
.scaled_linear_cgf <- function(x, idx, mb, nb) {
  active <- which(mb > 0 & mb < nb)
  groups <- idx[active]
  counts <- as.integer(mb[active])
  variance <- sum(vapply(active, function(b) {
    w <- mb[b] * (nb[b] - mb[b]) / (nb[b] * (nb[b] - 1))
    w * sum(x[idx[[b]]]^2)
  }, numeric(1)))
  # Only the last tilt belongs to this fit. Match it exactly because
  # the solver can visit very close arguments near the root.
  last <- NULL
  value <- NULL
  evaluate <- function(theta) {
    if (theta == 0) {
      return(c(0, 0, variance))
    }
    if (is.null(last) || theta != last) {
      value <<- .joint_tilt(theta, x, groups, counts)
      last <<- theta
    }
    value
  }
  list(cgf = function(theta) { evaluate(theta)[1] },
       d1 = function(theta) { evaluate(theta)[2] },
       d2 = function(theta) { evaluate(theta)[3] },
       mean = 0, variance = variance)
}

#' @export
print.fastperm_cgf <- function(x, ...) {
  cat("<fastperm_cgf> linear statistic under within-stratum permutation\n")
  cat(sprintf("  mean %.4g, sd %.4g, support [%.4g, %.4g]\n",
              x$mean, .linear_sd(x), x$supmin, x$supmax))
  invisible(x)
}
