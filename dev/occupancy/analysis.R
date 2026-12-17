rules <- c("map", "array", "ppm500", "ppm2500", "ppm10000", "ppm40000",
           "count16", "count64", "count256", "count1024")

choose_rules <- function(x) {
  x <- x[x$phase == "training", ]
  stopifnot(nrow(x) > 0, all(is.finite(x$seconds)), all(x$seconds > 0),
            all(table(x$case, x$rule, x$trial) == 1))
  # Give each case the same weight, regardless of how long it took.
  med <- aggregate(seconds ~ case + rule, x, median)
  score <- tapply(log(med$seconds), med$rule, mean)
  winner <- function(prefix) {
    candidates <- names(score)[startsWith(names(score), prefix)]
    candidates[which.min(score[candidates])]
  }
  c(winner("ppm"), winner("count"))
}

selection <- function(x) {
  groups <- split(x, list(x$host, x$layout), drop = TRUE)
  do.call(rbind, lapply(groups, function(rows) {
    chosen <- choose_rules(rows)
    data.frame(host = rows$host[1], layout = rows$layout[1],
               fraction = chosen[1], count = chosen[2])
  }))
}

check_grid <- function(x, cases) {
  stopifnot(length(unique(x$host)) == 1L, setequal(x$rule, rules),
            setequal(x$case, names(cases)), setequal(x$layout, c("full", "small")),
            setequal(x$trial, 1:10), setequal(x$position, 1:10),
            all(table(x$case, x$layout, x$trial, x$rule) == 1),
            all(table(x$case, x$layout, x$position, x$rule) == 1),
            all(table(x$case, x$layout, x$trial, x$position) == 1),
            all(x$phase == vapply(cases[x$case], function(d) { d$phase }, character(1))),
            all(is.finite(x$seconds)), all(x$seconds > 0), all(x$error < 1e-9))
}
