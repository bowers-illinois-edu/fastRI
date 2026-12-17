# Reproduce the comparison from the paired runs on both machines.
read_timing <- function(machine) {
  x <- read.csv(file.path("dev/riposte-sums", paste0(machine, ".csv")))
  stopifnot(nrow(x) == 24L, all(x$p >= 0 & x$p <= 1),
            setequal(x$seed, 901:903), setequal(x$B, c(1000, 10000)),
            setequal(x$engine, c("matrix", "direct")),
            all(with(x, table(outcomes, engine, B, seed)) == 1),
            all(x$draw_sum > 0 & x$total >= x$draw_sum))
  x$machine <- machine
  x
}

x <- rbind(read_timing("laptop"), read_timing("koelsch"))
groups <- with(x, interaction(outcomes, seed, B))
stopifnot(all(vapply(split(x$p, groups), function(p) {
  length(p) == 4L && length(unique(p)) == 1L
}, logical(1))))
times <- aggregate(cbind(encode, draw_sum, finish, total) ~ machine + outcomes + B + engine,
                   x, median)
print(times, digits = 5, row.names = FALSE)
