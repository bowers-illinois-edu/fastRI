# Use only the training cases. Prefer the first grid entry in a tie.
# Training arrays must all fit. Apply budget constraints at prediction.
select_rule <- function(x, grid) {
  train <- x[x$phase == "training", ]
  stopifnot(nrow(train) > 0, !anyDuplicated(train$case))
  score <- apply(grid, 1, function(r) {
    take_map <- train$gap >= r[1] & train$small >= r[2]
    take_full <- train$full <= r[3] * train$small
    seconds <- ifelse(take_map, train$t_map,
                      ifelse(take_full, train$t_full, train$t_small))
    mean(log(seconds))
  })
  grid[which.min(score), ]
}

grid_for <- function(rule) {
  # Let size-only rules use a byte cutoff and the ratio of the
  # two sizes. A gap-only rule must prefer one fixed array layout.
  gaps <- if (rule == "size") { 0 } else { c(Inf, 256, 128, 64, 32, 16, 8, 4, 2, 0) }
  bytes <- if (rule == "gap") { 0 } else { c(Inf, 2^(22:10), 0) }
  ratios <- if (rule == "gap") { c(0, Inf) } else { c(0, 2, 4, 8, 16, Inf) }
  as.matrix(expand.grid(gap = gaps, bytes = bytes, ratio = ratios))
}
