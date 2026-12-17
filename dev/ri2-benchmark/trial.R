# An external comparison through the existing ri2 API. We supply both
# the declaration and a matrix so ri2 uses its columns directly.
library(ri2)
source("R/assignment-batches.R")
source("R/complete-randomization.R")
source("R/blocked-randomization.R")
args <- commandArgs(TRUE)
design <- args[1]
draws <- as.integer(args[2])
size <- as.integer(args[3])
n <- 1000L
data <- data.frame(Z = rep(c(0, 1), n / 2), Y = sqrt(seq_len(n)))
blocks <- rep(1:20, each = 50)
if (design == "complete") {
  declaration <- randomizr::declare_ra(N = n, m = n / 2)
} else {
  stopifnot(design == "blocked")
  declaration <- randomizr::declare_ra(blocks = blocks, block_m = rep(25, 20))
}
# A nonlinear statistic keeps scoring in ri2.
difference <- function(d) {
  median(d$Y[d$Z == 1]) - median(d$Y[d$Z == 0])
}
seed <- as.integer(args[5])
set.seed(seed)
elapsed <- system.time({
  if (design == "complete") {
    draw <- complete_randomization_batches(n, sum(data$Z), draws, size)
  } else {
    draw <- blocked_randomization_batches(data$Z, blocks, draws, size)
  }
  parts <- list()
  repeat {
    Z <- draw()
    if (is.null(Z)) { break }
    part <- ri2::conduct_ri(test_function = difference, outcome = "Y",
                           declaration = declaration, permutation_matrix = Z,
                           data = data, sims = ncol(Z), p = "upper")
    parts[[length(parts) + 1L]] <- part$sims_df
  }
  # Summarize once so a short final batch has the right weight.
  fit <- part
  fit$sims_df <- do.call(rbind, parts)
  p <- summary(fit)$upper_p_value
})[["elapsed"]]
saveRDS(list(fit = fit, state = .Random.seed, draws = draws), args[4])
cat(design, draws, seed, size, elapsed, p, sep = ",")
