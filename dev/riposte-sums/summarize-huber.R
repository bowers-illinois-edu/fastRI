# Check the paired experiments before summarizing times. The checksum
# includes the signed totals, denominator, all mid-p values and RNG state.
read_runs <- function(machine) {
  path <- file.path("dev/riposte-sums", paste0("huber-", machine, ".csv"))
  x <- read.csv(path)
  small <- subset(x, n < 100000)
  large <- subset(x, n == 100000)
  stopifnot(nrow(small) == 48, nrow(large) == 2,
            setequal(small$n, c(500, 5000)),
            setequal(small$kind, c("places2", "digits15")),
            setequal(small$engine, c("block", "global")),
            setequal(small$B, c(1000, 10000)), setequal(small$seed, 901:903),
            all(with(small, table(n, kind, B, seed, engine)) == 1),
            all(large$engine == "block"), all(large$kind == "digits15"),
            all(large$seed == 901), setequal(large$B, c(1000, 10000)),
            all(x$peak_mib > x$score_mib),
            all(abs(x$score_mib - x$entries * 8 / 2^20) < 1e-10),
            all(x$total > 0), all(x$p > 0 & x$p < 1), all(nchar(x$sha256) == 64))
  x$machine <- machine
  x
}

x <- rbind(read_runs("laptop"), read_runs("koelsch"))
groups <- with(x, interaction(n, kind, B, seed, drop = TRUE))
stopifnot(all(vapply(split(x, groups), function(d) {
  length(unique(d$sha256)) == 1 && length(unique(d$p)) == 1
}, logical(1))))
report <- aggregate(cbind(prepare, sample_sum, order_p, total, score_mib, peak_mib) ~
                      machine + n + kind + B + engine, x, median)
print(report[with(report, order(n, kind, B, machine, engine)), ],
      digits = 5, row.names = FALSE)
