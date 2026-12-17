winning_rows <- function(x, grid) {
  train <- x[x$phase == "training", ]
  scores <- apply(grid, 1, function(r) {
    choose <- classify(train, r, 2^24)
    elapsed <- ifelse(choose == "map", train$t_map,
                      ifelse(choose == "small", train$t_small, train$t_full))
    mean(log(elapsed))
  })
  which(scores == min(scores))
}

classify <- function(x, r, budget) {
  use_map <- x$gap >= r[1] & x$small >= r[2]
  ifelse(use_map | x$small > budget, "map",
         ifelse(x$full <= budget & x$full <= r[3] * x$small, "full", "small"))
}

case_times <- function(x) {
  stopifnot(all(is.finite(x$seconds)), all(x$seconds > 0),
            all(with(x, table(case, rule, trial)) == 1))
  out <- data.frame(case = unique(x$case))
  for (rule in unique(x$rule)) {
    d <- x[x$rule == rule, ]
    out[[rule]] <- as.numeric(tapply(d$seconds, d$case, median)[out$case])
  }
  out
}

relative <- function(x, y) { exp(mean(log(x/y))) }
