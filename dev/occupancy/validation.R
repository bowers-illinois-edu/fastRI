validation_cases <- function(x, chosen) {
  valid <- x[x$phase == "validation", ]
  stopifnot(!anyDuplicated(chosen[c("host", "layout")]))
  parts <- split(valid, list(valid$host, valid$layout, valid$case), drop = TRUE)
  do.call(rbind, lapply(parts, function(d) {
    key <- d[1, c("host", "layout", "case")]
    use <- chosen[chosen$host == key$host & chosen$layout == key$layout, ]
    stopifnot(nrow(use) == 1L)
    elapsed <- function(rule) {
      values <- d$seconds[d$rule == rule]
      stopifnot(length(values) > 0L, all(is.finite(values)), all(values > 0))
      median(values)
    }
    moved <- function(rule) {
      value <- unique(d$moved[d$rule == rule])
      stopifnot(length(value) == 1L)
      value
    }
    data.frame(key, map = elapsed("map"), array = elapsed("array"),
               fraction = elapsed(use$fraction), count = elapsed(use$count),
               fraction_move = moved(use$fraction), count_move = moved(use$count))
  }))
}

compare_cases <- function(x) {
  ratio <- function(other) { exp(mean(log(x$fraction / other))) }
  # Ask two separate questions. Does crossing the threshold predict
  # which immediate method is faster? Did paying for the move save time?
  faster <- x$array < x$map
  clear <- x$array != x$map
  data.frame(host = x$host[1], layout = x$layout[1], cases = nrow(x),
             ratio_count = ratio(x$count), wins_count = sum(x$fraction < x$count),
             ratio_map = ratio(x$map), ratio_array = ratio(x$array),
             moves = sum(x$fraction_move),
             useful_moves = sum(x$fraction_move == 1 & x$fraction < x$map),
             decided = sum(clear),
             correct_fraction = sum(clear & (x$fraction_move == faster)),
             correct_count = sum(clear & (x$count_move == faster)))
}
