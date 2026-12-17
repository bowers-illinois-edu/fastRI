compare_layouts <- function(x) {
  keys <- c("host", "session", "case", "budget", "reduced")
  a <- aggregate(x["seconds"], x[c(keys, "layout", "storage", "bytes")], median)
  s <- merge(a[a$layout == "full", ], a[a$layout == "small", ],
             by = keys, suffixes = c("_full", "_small"))
  ratio <- s$seconds_full / s$seconds_small
  both <- s$storage_full == "array" & s$storage_small == "array"
  data.frame(s[keys], full_bytes = s$bytes_full, small_bytes = s$bytes_small,
             full = s$seconds_full, small = s$seconds_small,
             ratio, direct = ifelse(both, ratio, NA_real_))
}

winner <- function(r) {
  stopifnot(length(r) == 4L)
  if (anyNA(r)) { return("fallback") }
  if (all(r >= 1.10)) { return("small") }
  if (all(r <= 1 / 1.10)) { return("full") }
  "mixed"
}

decisions <- function(s) {
  groups <- split(s, list(s$case, s$budget, s$reduced))
  do.call(rbind, lapply(groups, function(d) {
    data.frame(d[1, c("case", "budget", "reduced")],
               winner = winner(d$direct), policy = winner(d$ratio))
  }))
}
