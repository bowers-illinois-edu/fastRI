# Run from this study directory. Neither this reader nor forecast() can
# access timings at the four other counts during the first phase.
source("predict.R")

read_pair <- function(phase) {
  read_one <- function(machine) {
    d <- read.csv(paste0(machine, "-", phase, ".csv"))
    check_times(d, phase)
    # Check within-machine agreement in addition to the two file hashes.
    for (g in split(d, list(d$n, d$m, d$seed, d$method), drop = TRUE)) {
      stopifnot(nrow(g) == 3, length(unique(g$rng)) == 1, length(unique(g$first)) == 1,
                g$joint[g$task == "labels"] == g$joint[g$task == "three"])
    }
    d[do.call(order, unname(as.list(d[keys]))), ]
  }
  x <- lapply(c(laptop = "laptop", koelsch = "koelsch"), read_one)
  for (key in c(keys, "rng", "hash", "first", "joint")) {
    stopifnot(identical(x$laptop[[key]], x$koelsch[[key]]))
  }
  x
}

combine <- function(x, fun) {
  do.call(rbind, lapply(names(x), function(machine) {
    data.frame(machine = machine, fun(x[[machine]], machine))
  }))
}

action <- commandArgs(TRUE)
stopifnot(length(action) == 1, action %in% c("save", "score"))
initial <- read_pair("initial")
predictions <- combine(initial, function(d, machine) { forecast(d) })
if (action == "save") {
  # Never silently replace a prediction or create one from later timings.
  stopifnot(!file.exists("predictions.csv"), !dir.exists("held"),
            !file.exists("laptop-held.csv"), !file.exists("koelsch-held.csv"))
  write.csv(predictions, "predictions.csv", row.names = FALSE)
  stopifnot(check_saved("predictions.csv"))
  print(predictions, row.names = FALSE)
} else {
  stopifnot(check_saved("predictions.csv"))
  saved <- read.csv("predictions.csv")
  stopifnot(isTRUE(all.equal(saved, predictions, check.attributes = FALSE,
                             tolerance = 1e-12)))
  held <- read_pair("held")
  scores <- combine(held, function(d, machine) {
    p <- saved[saved$machine == machine, ]
    a <- evaluate(p, d)
    # Compare with simply retaining the fastest method from 2048 units.
    b <- medians(initial[[machine]], "initial")
    b <- b[b$n == 2048 & b$m != 820, ]
    b$previous <- apply(b[starts], 1, function(row) { starts[which.min(row)] })
    a <- merge(a, b[c("task", "m", "previous")], by = c("task", "m"))
    old <- as.matrix(a[starts])[cbind(seq_len(nrow(a)), match(a$previous, starts))]
    a$unchanged <- old / pmin(a$direct, a$eighths, a$fair)
    a
  })
  stopifnot(nrow(scores) == 24)
  write.csv(scores, "scores.csv", row.names = FALSE)
  anchor <- combine(initial, function(d, machine) { medians(d, "initial") })
  write.csv(anchor, "initial-medians.csv", row.names = FALSE)
  for (g in c(split(scores, scores$machine), list(all = scores))) {
    r <- g[c("ratio", "fixed", "unchanged")]
    print(unique(g$machine))
    print(colSums(abs(r - 1) < 1e-10))
    print(vapply(r, max, numeric(1)))
  }
}
