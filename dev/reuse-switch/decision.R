# Require both a practical gain and agreement across paired seeds.
benefit <- function(baseline, reuse) {
  values <- c(baseline, reuse)
  stopifnot(length(baseline) == 4L, length(reuse) == 4L,
            all(is.finite(values) & values > 0))
  median(reuse) <= 0.95 * median(baseline) && sum(reuse < baseline) >= 3L
}

compare_times <- function(x) {
  ids <- c("n", "m", "task", "B", "seed")
  stopifnot(nrow(x) == 8L, !anyDuplicated(x[c(ids, "build")]),
            nrow(unique(x[ids[1:4]])) == 1L)
  a <- subset(x, build == "baseline")
  b <- subset(x, build == "reuse")
  paired <- merge(a, b, by = ids)
  old <- paired$elapsed.x
  new <- paired$elapsed.y
  better <- benefit(old, new)
  data.frame(x[1, ids[1:4]], baseline = median(old), reuse = median(new),
             wins = sum(new < old), better, min_ratio = min(old / new),
             max_ratio = max(old / new))
}

# We can recommend only the uninterrupted sequence of tested counts
# starting at the smallest. Zero means no such sequence.
prefix <- function(x) {
  stopifnot(nrow(x) > 0, !anyDuplicated(x$k), !anyNA(x[c("k", "laptop", "koelsch")]))
  x <- x[order(x$k), ]
  passed <- x$laptop & x$koelsch
  max(c(0, x$k[cumprod(passed) == 1]))
}

thresholds <- function(x) {
  group <- c("n", "arm", "task")
  stopifnot(!anyDuplicated(x[c(group, "B", "k")]), all(x$B %in% c(1000, 10000)))
  do.call(rbind, lapply(split(x, x[group], drop = TRUE), function(g) {
    a <- subset(g, B == 1000)
    b <- subset(g, B == 10000)
    stopifnot(setequal(a$k, b$k))
    chosen <- prefix(a)
    confirmed <- min(chosen, prefix(b))
    # Keep later successes visible even if an earlier count failed.
    passing <- function(z) { z$k[z$laptop & z$koelsch] }
    both <- intersect(passing(a), passing(b))
    later <- sort(both[both > confirmed])
    data.frame(g[1, group], chosen, confirmed,
               later = paste(later, collapse = " "))
  }))
}
