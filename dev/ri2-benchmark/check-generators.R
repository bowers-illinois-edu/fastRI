# Independent columns must have legal margins in every block. Check
# outside the clock, in pieces to avoid large temporary matrices.
check_draws <- function(Z, block, B) {
  stopifnot(is.matrix(Z), nrow(Z) == length(block), ncol(Z) == B)
  for (first in seq.int(1L, B, by = 200L)) {
    part <- Z[, first:min(B, first + 199L), drop = FALSE]
    stopifnot(all(part %in% 0:1), all(rowsum(part, block) == as.numeric(table(block))/2))
  }
}

check_fit <- function(fit, p, Z, data) {
  sims <- fit$sims_df
  stopifnot(nrow(sims) == ncol(Z), all(is.finite(sims$est_sim)),
            length(unique(sims$est_sim)) > 1L, is.finite(p), p >= 0, p <= 1)
  # Confirm ri2 scored the supplied columns, including the final one.
  # With an even number treated, the median averages the middle two rows.
  contrast <- function(z) {
    middle <- function(rows) {
      y <- sort(data$Y[rows])
      mean(y[c(length(y)/2, length(y)/2 + 1)])
    }
    middle(z == 1) - middle(z == 0)
  }
  stopifnot(all(sims$est_obs == contrast(data$Z)))
  for (j in c(1L, ncol(Z) %/% 2L, ncol(Z))) {
    stopifnot(sims$est_sim[j] == contrast(Z[, j]))
  }
}

# Compare the explicit randomizr matrix with ri2's own generation
# on identical draws. Different generators need not agree by seed.
check_default <- function(fit, declaration, data, difference, seed, B, state) {
  set.seed(seed)
  ref <- ri2::conduct_ri(test_function = difference, outcome = "Y", data = data,
                        declaration = declaration, sims = B, p = "upper")
  stopifnot(identical(ref$sims_df, fit$sims_df), identical(.GlobalEnv$.Random.seed, state))
  for (side in c("upper", "lower", "two-tailed")) {
    stopifnot(identical(summary(ref, p = side), summary(fit, p = side)))
  }
}

# The outcomes increase strictly in row order. Find the two middle
# treated rows and the two middle control rows without calling median().
check_all_scores <- function(fit, p, Z, data) {
  stopifnot(is.integer(Z), nrow(Z) == 1000, all(diff(data$Y) > 0))
  expected <- vapply(seq_len(ncol(Z)), function(j) {
    treated <- which(Z[, j] == 1L)[250:251]
    control <- which(Z[, j] == 0L)[250:251]
    mean(data$Y[treated]) - mean(data$Y[control])
  }, numeric(1))
  obs <- fit$sims_df$est_obs[1]
  # Mirror the upper-tail convention of jwbowers/ri2 at af0c7ea.
  cutoff <- obs - sqrt(.Machine$double.eps) * (abs(obs) + 1)
  stopifnot(all(fit$sims_df$est_sim == expected), mean(expected >= cutoff) == p)
}
