# Use integer division so the last eligible treated count rounds down.
studies <- function() {
  layout <- function(n, m) {
    list(widths = as.integer(n), counts = as.integer(m))
  }
  cases <- list()
  for (n in c(2500L, 4096L, 5000L, 12500L)) {
    k <- n %/% 50L
    for (m in c(n %/% 200L, k - 1L, k, k + 1L, n %/% 25L)) {
      cases[[paste(n, m, sep = "_")]] <- layout(n, m)
    }
  }
  cases$sparse <- layout(c(2500, 4096, 5000), c(12, 20, 25))
  cases$edge <- layout(c(2500, 4096, 5000), c(50, 81, 100))
  cases$alternate <- layout(c(5000, 2500, 4096, 2500), c(10, 51, 81, 2490))
  cases$mixed <- layout(c(2, 2500, 57, 4096, 2500, 56, 5000, 3),
                        c(1, 12, 28, 40, 1000, 21, 25, 0))
  cases$none <- layout(c(1000, 2500, 4096, 5000), c(2, 51, 4095, 5000))
  cases
}
