# For the timing and memory comparisons, match each smaller transfer to
# the current all-at-once run with the same recorded outcomes and seed.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) { args[1] } else { "dev/riposte-sums/batches-koelsch.csv" }
runs <- read.csv(path)
old <- read.csv("dev/riposte-sums/quadratic-cpp-koelsch.csv")
old <- subset(old, n == 5000 & engine == "both")
keys <- c("kind", "B", "seed")
stopifnot(nrow(runs) == 42L, all(runs$n == 5000), all(runs$engine == "both"),
          setequal(runs$kind, c("digits15", "places2")), setequal(runs$seed, 901:903),
          setequal(runs$B, c(1000, 10000)), all(runs$peak_mib > 0),
          all(runs$quadratic > 0), all(runs$p > 0 & runs$p <= 1),
          all(abs(with(runs, total - scores - prepare - draw_sum - quadratic - pvalues)) < 1e-8),
          nrow(old) == 12L, !anyDuplicated(old[keys]))
for (draws in c(1000, 10000)) {
  d <- subset(runs, B == draws)
  sizes <- if (draws == 1000) { c("all", "128", "512") } else { c("all", "128", "512", "2048") }
  stopifnot(setequal(d$eval_batch, sizes), all(with(d, table(kind, seed, eval_batch)) == 1L))
}

# Saved results include all exact sums, the quadratic, seven component
# p-values, combined p-values and the final random number state.
checked <- merge(runs, old[c(keys, "sha256")], by = keys, suffixes = c("", "_old"))
stopifnot(nrow(checked) == 42L, all(nchar(checked$sha256) == 64L),
          all(checked$sha256 == checked$sha256_old))
base <- subset(runs, eval_batch == "all")
x <- merge(runs, base[c(keys, "total", "peak_mib", "p")], by = keys,
           suffixes = c("", "_all"))
stopifnot(nrow(x) == 42L, all(x$p == x$p_all))
x$seconds_added <- x$total - x$total_all
x$mib_added <- x$peak_mib - x$peak_mib_all
x$eval_batch <- factor(x$eval_batch, levels = c("all", "2048", "512", "128"))
medians <- aggregate(cbind(total, quadratic, peak_mib, seconds_added, mib_added) ~
                       B + kind + eval_batch, x, median)
print(medians[with(medians, order(-B, kind, eval_batch)), ], digits = 6, row.names = FALSE)
# Show whether all seeds agree in direction. The medians alone can
# conceal a tradeoff between speed and peak memory in individual runs.
small <- subset(x, eval_batch != "all")
print(with(small, table(B, kind, seconds_added < 0, mib_added < 0)))
print(small[with(small, order(-B, kind, seed, eval_batch)),
            c(keys, "eval_batch", "seconds_added", "mib_added")], digits = 5, row.names = FALSE)
