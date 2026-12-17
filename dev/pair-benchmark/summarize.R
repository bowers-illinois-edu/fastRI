# Run from the fastRI root. Only elapsed time and process memory should
# vary between machines. Each hash covers the sums and the final RNG state.
results <- function(machine) {
  files <- sprintf("dev/pair-benchmark/%s-%d.csv", machine, c(10000L, 100000L))
  d <- do.call(rbind, lapply(files, read.csv))
  expected <- expand.grid(design = c("pairs", "mixed", "other"),
                          B = c(1000, 10000), seed = 901:903,
                          method = c("current", "prototype", "libcoin"))
  for (size in c(10000L, 100000L)) {
    subset <- d[d$n == size, names(expected)]
    grid <- if (size == 10000L) { expected } else { expected[expected$seed == 901, ] }
    stopifnot(nrow(subset) == nrow(grid), nrow(merge(subset, grid)) == nrow(grid),
              !anyDuplicated(subset))
  }
  stopifnot(all(d$ties <= d$hits), all(d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14))
  d[order(d$n, d$B, d$design, d$method, d$seed), ]
}

mac <- results("laptop")
linux <- results("koelsch")
compare <- setdiff(names(mac), c("elapsed", "peak_mib"))
stopifnot(identical(mac[compare], linux[compare]))
d <- rbind(data.frame(machine = "laptop", mac),
           data.frame(machine = "koelsch", linux))
summary_rows <- aggregate(cbind(elapsed, peak_mib) ~ machine + n + B + design + method,
                          data = d, FUN = median)
print(reshape(summary_rows, direction = "wide", timevar = "method",
              idvar = c("machine", "n", "B", "design")), row.names = FALSE)
