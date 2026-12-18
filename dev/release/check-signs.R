# The companion Python script supplies identical binary scores to both
# calculations. Compare signs with exact rational sums, including zero.
source("R/reflected-sign.R")
path <- commandArgs(TRUE)[1]
values <- readBin(path, "double", n = file.size(path) / 8, endian = "little")
cases <- matrix(values, ncol = 5, byrow = TRUE)
groups <- split(seq_len(nrow(cases)), cases[, 1])
matches <- vapply(groups, function(rows) {
  x <- cases[rows, , drop = FALSE]
  .reflected_sign(x[, 2], x[, 3], x[, 4]) == x[1, 5]
}, logical(1))
print(table(matches))
stopifnot(length(matches) == 1200L, all(matches))
