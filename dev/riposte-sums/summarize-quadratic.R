# Compare fresh runs by seed. The earlier one-pass runs supply an
# independent record of the expected answers, not the timing baseline.
read_runs <- function(machine) {
  path <- function(prefix) {
    file.path("dev/riposte-sums", paste0(prefix, "-", machine, ".csv"))
  }
  d <- read.csv(path("quadratic-cpp"))
  prior <- subset(read.csv(path("joint")), engine == "joint")
  keys <- c("n", "kind", "B", "seed")
  stopifnot(nrow(prior) == 24L, !anyDuplicated(prior[keys]),
            nrow(d) == 96L, setequal(d$n, c(500, 5000)),
            setequal(d$kind, c("places2", "digits15")),
            setequal(d$B, c(1000, 10000)), setequal(d$seed, 901:903),
            setequal(d$engine, c("joint", "cov", "eval", "both")),
            all(with(d, table(n, kind, B, seed, engine)) == 1L),
            all(d$peak_mib > 0), all(d$quadratic > 0), all(d$p > 0 & d$p <= 1),
            all(abs(with(d, total - scores - prepare - draw_sum -
                           quadratic - pvalues)) < 1e-8))
  d$position <- rep(1:4, 24L)
  stopifnot(all(with(d, table(position, engine)) == 6L))
  x <- merge(d, prior[c(keys, "sha256")], by = keys, suffixes = c("", "_prior"))
  stopifnot(nrow(x) == 96L, all(nchar(x$sha256) == 64L),
            all(x$sha256 == x$sha256_prior))
  x$machine <- machine
  x
}

runs <- rbind(read_runs("laptop"), read_runs("koelsch"))
groups <- with(runs, interaction(n, kind, B, seed))
stopifnot(all(vapply(split(runs, groups), function(x) {
  # One binary result across the four methods on both machines.
  length(unique(x$sha256)) == 1L && length(unique(round(x$p * (x$B + 1)))) == 1L
}, logical(1))))

keys <- c("machine", "n", "kind", "B", "seed")
times <- reshape(runs[c(keys, "engine", "total", "peak_mib", "quadratic")],
                 idvar = keys, timevar = "engine", direction = "wide")
stopifnot(nrow(times) == 48L, !anyNA(times))
times$speedup <- times$total.joint / times$total.both
times$memory_change <- times$peak_mib.both - times$peak_mib.joint
times$best <- with(times, total.both < pmin(total.cov, total.eval, total.joint))
summary <- aggregate(. ~ machine + n + kind + B, times[setdiff(names(times), c("seed", "best"))],
                     median)
options(width = 240)
print(summary[with(summary, order(n, kind, B, machine)), ], digits = 5, row.names = FALSE)
print(with(times, table(machine, B, best)))
print(with(times, table(machine, B, total.both < total.joint)))
print(with(times, table(machine, B, peak_mib.both < peak_mib.joint)))
print(with(times, table(machine, B, total.cov < total.eval)))
print(with(summary, table(machine, B, total.both < pmin(total.cov, total.eval, total.joint))))
print(range(summary$speedup))
print(range(summary$peak_mib.both - summary$peak_mib.joint))
print(aggregate(peak_mib ~ engine + machine, runs, max))
print(aggregate(cbind(scores, prepare, draw_sum, quadratic, pvalues, total) ~ machine + kind + B,
                subset(runs, n == 5000 & engine == "both"), median))
