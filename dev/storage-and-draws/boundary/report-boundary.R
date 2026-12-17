# Run from dev/storage-and-draws/boundary after both machines finish.
# Reuse the tested expectations from the previous study.
source("boundary.R")
laptop <- read.csv("laptop.csv")
koelsch <- read.csv("koelsch.csv")
stopifnot(agree(laptop, koelsch), all(laptop$B == 10000), all(koelsch$B == 10000))

# The expected numbers use only the design. Compute them once.
grid <- expand.grid(n = 1023:1025, m = targets, method = starts,
                    stringsAsFactors = FALSE)
w <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  cbind(g, work(g$n, g$m, g$method))
}))
write.csv(w, "expected.csv", row.names = FALSE)
d <- rbind(data.frame(machine = "laptop", times(laptop)),
           data.frame(machine = "koelsch", times(koelsch)))
write.csv(d, "summary.csv", row.names = FALSE)

# Use the closest observed times for the same task on that machine.
# Take the increase for fair labels at 410 treated as the estimated
# penalty for repeating R's internal draws. Predict the 3/8 time at
# 1025 from its time at 1024 by scaling with the expected proposals.
# This is an exploratory comparison, not an assumption about the CPU.
proposals <- function(count, start) {
  a <- w$proposals[w$n == 1025 & w$m == count & w$method == start]
  stopifnot(length(a) == 1)
  a
}
before <- subset(d, n == 1024)
after <- subset(d, n == 1025)
x <- merge(before, after, by = c("machine", "task", "m"),
           suffixes = c("_before", "_after"))
changes <- subset(x, m == 410, select = c(machine, task, fair_before, fair_after))
changes$per_proposal <- (changes$fair_after - changes$fair_before) /
  proposals(410, "fair")
x <- merge(x, changes[c("machine", "task", "per_proposal")],
           by = c("machine", "task"))
x$estimated <- x$eighths_before + x$per_proposal *
  vapply(x$m, proposals, numeric(1), start = "eighths")
stopifnot(nrow(x) == 30, all(is.finite(x$estimated)))
write.csv(x[c("machine", "task", "m", "eighths_before", "estimated",
              "eighths_after", "direct_after", "fair_after")],
          "prediction.csv", row.names = FALSE)

# Score the two ways of counting work against all three timed methods.
for (goal in c("calls", "uniforms")) {
  ratios <- numeric(nrow(d))
  for (i in seq_len(nrow(d))) {
    a <- w[w$n == d$n[i] & w$m == d$m[i], ]
    method <- a$method[which.min(a[[goal]])]
    ratios[i] <- d[[method]][i] / min(unlist(d[i, starts]))
  }
  d[[goal]] <- ratios
}
for (machine in unique(d$machine)) {
  r <- d[d$machine == machine, c("calls", "uniforms", "ratio")]
  print(machine)
  print(colSums(r == 1))
  print(vapply(r, max, numeric(1)))
}
print(subset(x, m == 330, select = c(machine, task, estimated, eighths_after)))

