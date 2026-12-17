n <- 10000L
k <- 0:n
p <- dbinom(k, n, 0.5)
# cost[j+1] is the expected number of uniform row draws to
# remove all j treated labels, trying again on a control.
cost <- c(0, cumsum(n / seq_len(n)))
for (m in c(1000, 3000, 4000, 4900, 5000, 5100, 6000, 7000, 9000)) {
  # Above target, remove treated labels. Below it, remove controls.
  retries_included <- ifelse(k >= m, cost[k+1] - cost[m+1],
                             cost[n-k+1] - cost[n-m+1])
  rows <- sum(p * retries_included)
  # Independently sum over each count the correction must pass.
  down <- (m+1):n
  up <- 0:(m-1)
  direct <- sum(pbinom(down-1, n, 0.5, lower.tail = FALSE) * n / down) +
    sum(pbinom(up, n, 0.5) * n / (n - up))
  stopifnot(abs(rows - direct) < 1e-8)
  print(c(target = m, switches = sum(p * abs(k-m)), attempts = rows,
          total_calls = ceiling(n/30) + rows))
}
