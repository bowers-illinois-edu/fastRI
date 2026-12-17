# Run after both comparisons, with one CSV path per computer.
source("test-results.R")
stopifnot(length(paths) == 2)
x <- do.call(rbind, lapply(paths, read.csv))
keys <- c("host", "design", "B")
times <- c("elapsed", "sum_time", "score", "covariance", "quadratic", "combine", "peak_mib")
medians <- aggregate(x[times], x[c(keys, "method")], median)
out <- reshape(medians, idvar = keys, timevar = "method", direction = "wide")
wide <- reshape(x[c(keys, "method", "seed", times)], idvar = c(keys, "seed"),
                timevar = "method", direction = "wide")
for (field in c("elapsed", "sum_time", "peak_mib")) {
  a <- paste0(field, ".labels")
  b <- paste0(field, ".sums")
  counts <- aggregate(list(faster = wide[[b]] < wide[[a]]), wide[keys], sum)
  names(counts)[ncol(counts)] <- paste0(field, "_lower")
  out <- merge(out, counts, by = keys)
  out[[paste0(field, "_ratio")]] <- out[[a]] / out[[b]]
}
write.csv(out, "summary.csv", row.names = FALSE)
print(out[c(keys, "sum_time.labels", "sum_time.sums", "elapsed.labels", "elapsed.sums",
            "peak_mib.labels", "peak_mib.sums", "elapsed_lower", "sum_time_lower")],
      digits = 4, row.names = FALSE)
print(aggregate(rows ~ host + method, x, sum))
print(aggregate(peak_mib ~ host + method, x, max))
