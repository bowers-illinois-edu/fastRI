# Run in dev/ri2-benchmark after both comparisons.
read_runs <- function(file, integers) {
  x <- read.csv(file, stringsAsFactors = FALSE)
  key <- c("design", "draws", "seed", "method")
  grid <- expand.grid(design = c("complete", "blocked", "pairs"),
                      draws = c(1000, 10000), seed = 701:703,
                      method = c("randomizr", "fastRI", "prototype"),
                      stringsAsFactors = FALSE)
  # The original files predate support for a single block of 1,000.
  if (!any(x$design == "complete" & x$method == "prototype")) {
    grid <- subset(grid, design != "complete" | method != "prototype")
  }
  stopifnot(nrow(x) == nrow(grid), !anyDuplicated(x[key]), !anyNA(x),
            nrow(merge(x, grid, by = key)) == nrow(grid),
            all(x$elapsed >= x$generated), all(x$generated >= 0),
            all(x$storage == ifelse(integers | x$method == "randomizr",
                                    "integer", "double")))
  x$scoring <- x$elapsed - x$generated
  x
}

original <- read_runs("generators.csv", FALSE)
converted <- read_runs("generators-integer.csv", TRUE)
# A storage change must leave the p-value unchanged for each seed.
# Different generators may give different assignments at that seed.
stopifnot(nrow(merge(original, converted,
                     by = c("design", "draws", "seed", "method", "p"))) == nrow(original))
x <- rbind(original, converted)
x$run <- rep(c("original", "integer"), each = nrow(original))
medians <- aggregate(cbind(generated, scoring, elapsed, matrix_bytes) ~
                       run + design + draws + method + storage, x, median)
for (column in c("generated", "scoring", "elapsed")) {
  medians[[column]] <- round(medians[[column]], 3)
}
write.csv(medians, "generator-summary.csv", row.names = FALSE)
print(medians, row.names = FALSE)
