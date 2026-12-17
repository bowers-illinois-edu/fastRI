# Exercise the existing ri2 interface with nonzero effects and named
# arms. Relabel the zero and one indicators before passing them to ri2.
library(ri2)
source("R/assignment-batches.R")
source("R/complete-randomization.R")
source("R/blocked-randomization.R")
groups <- rep(c("b", "a", "c"), 2)
# Put control first even though its label sorts after the treated label.
arms <- c("untreated", "active")
z <- c(1, 0, 1, 0, 1, 0)
baseline <- c(1, 2, 4, 8, 16, 32)
dat <- data.frame(Z = factor(arms[z + 1], levels = arms), Y = baseline + 2*z)
decl <- randomizr::declare_ra(blocks = groups, block_m = rep(1, 3), conditions = arms)
difference <- function(d) {
  stopifnot(identical(levels(d$Z), arms))
  treated <- d$Z == "active"
  # Every simulated outcome must satisfy the sharp hypothesis.
  stopifnot(all(d$Y == baseline + 2*treated))
  mean(d$Y[treated]) - mean(d$Y[!treated])
}
score <- function(Z) {
  labels <- matrix(arms[Z + 1], nrow = length(z))
  conduct_ri(test_function = difference, declaration = decl, data = dat,
             outcome = "Y", sharp_hypothesis = 2, permutation_matrix = labels,
             sims = ncol(Z))
}

# Enumerate the eight assignments. Repeat one deliberately for a
# final batch of one column. Two runs must retain that duplicate.
top <- t(as.matrix(expand.grid(rep(list(0:1), 3))))
Z <- unname(rbind(top, 1 - top))
Z <- cbind(Z, Z[, 1])
full <- score(Z)
draw <- assignment_batches(Z, 4)
parts <- list(score(draw()), score(draw()), score(draw()))
stopifnot(is.null(draw()))
combined <- parts[[1]]
combined$sims_df <- do.call(rbind, lapply(parts, function(x) { x$sims_df }))
stopifnot(identical(combined$sims_df, full$sims_df))
for (side in c("upper", "lower", "two-tailed")) {
  stopifnot(identical(summary(combined, p = side), summary(full, p = side)))
}

# Check that changing the storage type leaves the assignments intact.
# Row order interleaves pairs, so adjacent rows are not partners.
set.seed(701)
G <- blocked_randomization_batches(z, groups, 100, 100)()
stopifnot(all(G[1:3, ] + G[4:6, ] == 1))
as_int <- G
storage.mode(as_int) <- "integer"
stopifnot(identical(score(G)$sims_df, score(as_int)$sims_df))
