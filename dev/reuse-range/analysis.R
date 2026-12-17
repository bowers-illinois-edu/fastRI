# Reuse the criterion from the earlier comparison. Pair by seed
# before counting wins because we alternate which version runs first.
compare_pair <- function(pair) {
  stopifnot(nrow(pair) == 8L, !anyNA(pair$seed),
            !anyDuplicated(pair[c("seed", "build")]))
  two <- pair[pair$build == "two", ]
  four <- pair[pair$build == "four", ]
  stopifnot(nrow(two) == 4L, nrow(four) == 4L, setequal(two$seed, four$seed))
  a <- two$elapsed
  b <- four$elapsed[match(two$seed, four$seed)]
  data.frame(two = median(a), four = median(b), wins = sum(b < a),
             saved = 100 * (1 - median(b) / median(a)),
             gain = benefit(a, b), loss = benefit(b, a))
}

last_supported <- function(g) {
  # A missing count must never appear to extend the range.
  d <- designs()
  n <- unique(g$n)
  stopifnot(length(n) == 1L, n %in% d$n, !anyNA(g[c("gain", "loss")]))
  counts <- d[d$n == n, ]
  need <- merge(counts, expand.grid(host = c("laptop", "koelsch"), round = 1:3,
                                    stringsAsFactors = FALSE), by = NULL)
  stopifnot(!anyDuplicated(g[c("m", "host", "round")]),
            nrow(g) == nrow(need), nrow(merge(g, need, by = names(need))) == nrow(need))
  long <- g[g$round > 1, ]
  if (any(!long$changed & (long$gain | long$loss))) {
    return(NA_integer_)
  }
  last <- n %/% 50L
  for (k in sort(counts$m[counts$changed])) {
    if (!all(long$gain[long$m == k])) {
      break
    }
    last <- k
  }
  last
}
