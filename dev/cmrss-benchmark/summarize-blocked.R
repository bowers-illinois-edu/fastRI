# Run from the fastRI root with both sets of CSV files in a directory
# named on the command line. Supply laptop, koelsch or both after it.
args <- commandArgs(TRUE)
folder <- args[1]
machines <- args[-1]
stopifnot(length(machines) %in% 1:2)
keys <- c("design", "scores", "seed")
results <- c("p", "finite", "lower60", "lower64")

read_runs <- function(machine) {
  read_one <- function(prefix) {
    read.csv(file.path(folder, paste0(prefix, "-", machine, ".csv")))
  }
  x <- read_one("blocked")
  native <- read_one("native")
  stopifnot(nrow(x) == 72L, nrow(native) == 36L, all(native$sampler == "native"),
            all(x$elapsed >= x$null_seconds), all(is.na(native$null_seconds)))
  allowed <- ifelse(x$design == "larger", "cpp", "cpp_pairs")
  stopifnot(all(x$sampler == "CMRSS" | x$sampler == allowed))
  # Verify CMRSS in the common scoring code against direct CMRSS calls.
  paired <- merge(subset(x, sampler == "CMRSS"), native, by = keys)
  stopifnot(nrow(paired) == 36L)
  for (name in results) {
    stopifnot(identical(paired[[paste0(name, ".x")]], paired[[paste0(name, ".y")]]))
  }
  x <- rbind(x, native)
  x$engine <- ifelse(x$sampler %in% c("cpp", "cpp_pairs"), "fastRI", x$sampler)
  stopifnot(all(x$n == 64), all(x$B == 10000), all(x$batch_size == x$B),
            all(x$seed %in% 601:604), all(x$p >= 0 & x$p <= 1),
            all(x$elapsed > 0), all(x$peak_mib > 0), all(x$finite %in% 1:64),
            all(x$lower60 <= x$lower64),
            all(with(x, table(design, scores, seed, engine)) == 1))
  x
}

runs <- lapply(machines, read_runs)
for (i in seq_along(runs)) {
  cat(machines[i], "\n")
  x <- runs[[i]]
  # Medians over seeds within each design and choice of scores.
  med <- aggregate(x[c("elapsed", "null_seconds", "peak_mib")],
                   x[c("design", "scores", "engine")], median)
  print(med[order(med$design, med$scores, med$engine), ], row.names = FALSE, digits = 5)
  # Compare each fastRI run to both baselines at the same seed.
  for (reference in c("native", "CMRSS")) {
    paired <- merge(subset(x, engine == reference), subset(x, engine == "fastRI"),
                    by = keys, suffixes = c(".ref", ".fast"))
    cat("Baseline", reference, "\n")
    print(aggregate(cbind(faster = elapsed.fast < elapsed.ref,
                          lower_peak = peak_mib.fast < peak_mib.ref,
                          changed_p = p.fast != p.ref,
                          changed_limit60 = lower60.fast != lower60.ref) ~ design,
                    paired, sum), row.names = FALSE)
  }
}

if (length(runs) == 2L) {
  # The timed runs save just these summaries. Separate tests compare
  # every statistic and confidence limit on identical assignments.
  both <- merge(runs[[1]], runs[[2]], by = c(keys, "sampler"))
  stopifnot(nrow(both) == 108L)
  cat("Differences between machines\n")
  print(vapply(results, function(column) {
    sum(both[[paste0(column, ".x")]] != both[[paste0(column, ".y")]])
  }, integer(1)))
}

# The optional back-to-back Koelsch timings use one CPU and alternate
# which version starts first. Check each result against the original.
repeat_path <- file.path(folder, "paired-koelsch.csv")
if ("koelsch" %in% machines && file.exists(repeat_path)) {
  x <- read.csv(repeat_path)
  prior <- runs[[match("koelsch", machines)]]
  repeated <- merge(x, prior, by = c(keys, "sampler"))
  stopifnot(nrow(repeated) == 24L, !anyDuplicated(x[c(keys, "sampler")]),
            all(x$scores == "polynomial1"), all(x$sampler != "CMRSS"))
  for (name in results) {
    stopifnot(identical(repeated[[paste0(name, ".x")]], repeated[[paste0(name, ".y")]]))
  }
  print(aggregate(cbind(elapsed, peak_mib) ~ design + sampler, x, median))
  paired <- merge(subset(x, sampler == "native"), subset(x, sampler != "native"),
                  by = keys, suffixes = c(".native", ".fast"))
  print(paired[c("design", "seed", "elapsed.native", "elapsed.fast")], row.names = FALSE)
}
