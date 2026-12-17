# Compare all statistics, not just the final p-value. With identical
# assignments a different batch size should have no effect on ri2.
args <- commandArgs(TRUE)
full <- readRDS(args[1])
batches <- readRDS(args[2])
stopifnot(identical(full$state, batches$state),
          identical(full$fit$sims_df, batches$fit$sims_df),
          nrow(full$fit$sims_df) == full$draws,
          all(is.finite(full$fit$sims_df$est_sim)),
          length(unique(full$fit$sims_df$est_sim)) > 1L)
library(ri2)
for (side in c("upper", "lower", "two-tailed")) {
  stopifnot(identical(summary(full$fit, p = side), summary(batches$fit, p = side)))
}
