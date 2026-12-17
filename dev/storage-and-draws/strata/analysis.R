# Reuse the same criterion as the original complete-randomization
# comparison. Evaluate the actual C++ rule separately from candidate
# times obtained by looking up the corresponding forced method.
source("../range/switch.R")

selected <- function(n, m, current = FALSE) {
  smaller <- 100 * pmin(m, n - m)
  if (current) {
    return(ifelse(smaller >= 45 * n, "fair", "direct"))
  }
  ifelse(smaller < 32 * n, "direct",
         ifelse(smaller <= 43 * n, "eighths", "fair"))
}

compare <- function(d) {
  groups <- c("machine", "id", "B")
  key <- c(groups, "seed")
  methods <- c("current", "rule", "direct", "eighths", "fair", "libcoin")
  stopifnot(setequal(d$method, methods), setequal(d$seed, 901:903),
            !anyDuplicated(d[c(key, "method")]))
  # A mixed design has no single width or count. Keep these out of
  # the grouping variables so aggregate does not discard those rows.
  wide <- reshape(d[c(key, "method", "elapsed")], idvar = key,
                  timevar = "method", direction = "wide")
  stopifnot(!anyNA(wide), nrow(wide) == 3 * nrow(unique(d[groups])))
  names(wide) <- sub("^elapsed[.]", "", names(wide))
  times <- aggregate(wide[methods], wide[groups], median)
  indicators <- data.frame(faster = wide$rule < wide$libcoin,
                           tied = wide$rule == wide$libcoin,
                           faster_current = wide$rule < wide$current,
                           tied_current = wide$rule == wide$current)
  counts <- aggregate(indicators, wide[groups], sum)
  info <- unique(d[c("id", "width", "count")])
  stopifnot(!anyDuplicated(info$id))
  result <- merge(info, merge(times, counts, by = groups), by = "id")
  result[order(result$B, result$machine, result$width, result$count, result$id), ]
}

by_width <- function(d) {
  # Scale to the denominator used in ../range/switch.R without rounding
  # 19/60 or 26/60. The actual sample sizes are in the raw files.
  rules <- lapply(split(d, d$width), function(group) {
    group$treated <- 10000 * group$count / group$width
    data.frame(width = group$width[1], compare_rules(group))
  })
  do.call(rbind, rules)
}
