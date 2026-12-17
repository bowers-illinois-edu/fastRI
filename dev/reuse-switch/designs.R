# The same count is used for the smaller group on both sides of 50%.
designs <- function() {
  counts <- list(
    "57" = c(1, 2, 4, 6, 9, 12, 16, 19, 23, 28),
    "100" = c(1, 2, 5, 10, 15, 20, 25, 33, 40, 49),
    "820" = c(1, 4, 8, 16, 41, 82, 123, 164, 205, 273, 328, 409),
    "2049" = c(1, 2, 10, 20, 41, 102, 205, 307, 410, 512, 683, 820, 1024),
    "10000" = c(1, 2, 10, 50, 100, 200, 500, 1000, 1500, 2000, 2500, 3333, 4000, 4999)
  )
  do.call(rbind, lapply(names(counts), function(id) {
    n <- as.integer(id)
    k <- as.integer(counts[[id]])
    data.frame(n, m = c(k, n - k))
  }))
}
