# Compare the rerun with the original run, including the same build
# and the original number of repetitions for each pair.
x <- read.csv("results.csv")
y <- read.csv("memory-repeat.csv")
wanted <- subset(x, task == "labels" & ((design == "820_4" & B == 10000) |
                                          (design == "2049_1229" & B == 1000)))
stopifnot(nrow(wanted) == 16L, nrow(y) == 16L,
          identical(names(x), names(y)))
fields <- setdiff(names(x), c("elapsed", "cpu", "peak_mib", "session"))
stopifnot(nrow(merge(wanted, y, by = fields)) == 16L,
          !anyDuplicated(y[fields]), !anyNA(y$session), !anyDuplicated(y$session),
          is.numeric(y$peak_mib), all(is.finite(y$peak_mib) & y$peak_mib > 0))
print(aggregate(peak_mib ~ design + build, y, range))
