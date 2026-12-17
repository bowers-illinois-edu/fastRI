designs <- function() {
  do.call(rbind, lapply(c(2500L, 4096L, 5000L, 12500L), function(n) {
    # Round down at quarter percentage points. Add the first count
    # above 2% separately and keep two unchanged counts per size.
    m <- c(n %/% 50L + 0:1, (n * (9:16)) %/% 400L, n %/% 25L + 1L)
    data.frame(n, m, changed = m * 50L > n & m * 25L <= n)
  }))
}
