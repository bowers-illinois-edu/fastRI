# Four pairs. The outcomes differ by 2, 4, 6 and 8 within the pairs.
# Centering each treatment indicator at 1/2 gives contributions of
# +/-1, +/-2, +/-3 and +/-4. The observed sum is 1 + 2 - 3 + 4 = 4.
block <- rep(1:4, 2)
y <- c(2, 4, 6, 8, 0, 0, 0, 0)
z <- c(1, 1, 0, 1, 0, 0, 1, 0)
first <- t(as.matrix(expand.grid(rep(list(0:1), 4))))
Z <- unname(rbind(first, 1 - first))
observed <- sum((z - 0.5) * y)
scores <- drop(crossprod(y, Z - 0.5))
stopifnot(observed == 4, sum(scores == observed) == 2,
          mean(scores >= observed) == 5/16, mean(scores^2 >= observed^2) == 10/16)

# Reverse pairs 1 and 2 together, independently of pairs 3 and 4.
# Construct every assignment explicitly instead of using signed totals.
group <- rep(c(1, 1, 2, 2), 2)
reversed <- Z
reversed[group == 1, ] <- 1 - Z[group == 1, ]
other <- drop(crossprod(y, reversed - 0.5))
all_scores <- rbind(scores, other, -scores, -other)
upper <- colMeans(all_scores >= observed)
quadratic <- colMeans(all_scores^2 >= observed^2)
stopifnot(mean(upper) == 5/16, mean(quadratic) == 10/16,
          var(upper) < var(as.numeric(scores >= observed)))

if (!("--reference-only" %in% commandArgs(trailingOnly = TRUE))) {
  source("dev/outcome-tests/reversals.R")
  # Return ONE contribution per independent assignment. Counting each
  # reversal separately would overstate precision. A one-sided test must
  # retain both signs, even when we exploit symmetry for the square.
  for (kind in c("upper", "quadratic")) {
    expected <- if (kind == "upper") { upper } else { quadratic }
    actual <- reversal_tail(z, block, y, Z, group, kind)
    stopifnot(identical(as.numeric(actual), as.numeric(expected)))
    # Adding a constant within each pair leaves all contrasts unchanged.
    shifted <- y + 10 * block
    stopifnot(identical(actual, reversal_tail(z, block, shifted, Z, group, kind)))
    tied <- reversal_tail(z, block, rep(1, 8), Z, group, kind)
    stopifnot(length(tied) == 16, all(tied == 1))
  }
  # Flipping treatment in a triple would change its treated count.
  bad <- c(1, 0, 0)
  invalid <- try(reversal_tail(bad, rep(1, 3), 1:3, matrix(bad), rep(1, 3),
                               "upper"), silent = TRUE)
  stopifnot(inherits(invalid, "try-error"))
}
