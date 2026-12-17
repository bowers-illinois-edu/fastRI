# Run beside the compiled probe, with both CSV paths. Validate first.
source("test-results.R")
stopifnot(length(runs) == 2)
d <- do.call(rbind, runs)
keys <- c("host", "design", "B", "task")
wide <- reshape(d[c(keys, "seed", "build", "elapsed", "peak_mib")],
                idvar = c(keys, "seed"), timevar = "build", direction = "wide")
stopifnot(!anyNA(wide))
out <- aggregate(wide[grep("^(elapsed|peak_mib)", names(wide))], wide[keys], median)
for (method in c("planned", "greedy")) {
  field <- paste0("elapsed.", method)
  wins <- aggregate(list(wins = wide[[field]] < wide$elapsed.baseline), wide[keys], sum)
  names(wins)[ncol(wins)] <- paste0(method, "_wins")
  out <- merge(out, wins, by = keys)
  out[[paste0(method, "_ratio")]] <- out$elapsed.baseline / out[[field]]
}
write.csv(out, "summary.csv", row.names = FALSE)
print(aggregate(verified ~ host + task, d, sum))
print(aggregate(peak_mib ~ host + task + build, d, max))
rows <- subset(out, B == 10000 & task == "test")
print(cbind(rows[c("host", "design")], round(1000 * rows[grep("^elapsed", names(rows))], 3),
            rows[c("planned_wins", "greedy_wins")]), row.names = FALSE)

# Restrict predictions to complete designs in which we select one arm.
# The mixed case also uses fixed, paired, numbered and balanced strata.
source("test-plan.R")
records <- list()
for (design in setdiff(designs, "mixed")) {
  layout <- as.integer(strsplit(design, "_", fixed = TRUE)[[1]])
  n <- layout[1]
  k <- min(layout[2], n - layout[2])
  for (method in builds) {
    sizes <- if (method == "baseline") { rep(1L, k) } else { plan(n, k, method) }
    records[[length(records) + 1L]] <- data.frame(
      design, method, groups = paste(sizes, collapse = "+"), calls = cost(sizes, n))
  }
}
predictions <- do.call(rbind, records)
write.csv(predictions, "expected.csv", row.names = FALSE)
print(reshape(predictions[c("design", "method", "calls")], idvar = "design",
              timevar = "method", direction = "wide"), row.names = FALSE)
