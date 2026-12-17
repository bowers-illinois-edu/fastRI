# From the repo root with the revised package installed, run
# Rscript --vanilla dev/array-layout/verify-layout.R
source("dev/rank-storage/study.R")
ds <- read_cases("dev/rank-storage/scores.csv")
# Compare to the installed package in the original experiment. Both
# hosts used the same scores, with a different size per probability.
host <- switch(as.character(.Machine$sizeof.longdouble),
               "8" = "laptop", "16" = "koelsch", stop("No matching baseline"))
old <- read.csv("dev/array-layout/medians.csv")
old <- old[old$host == host & old$session == 1 & !old$reduced, ]
stopifnot(length(ds) == 55, nrow(old) == 110,
          all(table(old$case, old$budget) == 1), setequal(old$case, names(ds)),
          setequal(old$budget, 2^c(21, 24)))
for (i in seq_len(nrow(old))) {
  a <- old[i, ]
  d <- ds[[a$case]]
  f <- fastRI:::.exact_linear_tail(d$y, d$z, d$b, max_array_bytes = a$budget,
                                   diagnostics = TRUE)
  # Only shrink arrays where the previous version actually allocated them.
  array <- a$full_bytes > 0
  stopifnot(abs(f$p.value / d$p - 1) < 1e-11,
            f$storage == if (array) { "array" } else { "map" },
            f$array_bytes == if (array) { a$small_bytes } else { 0 })
}
message("Verified 55 rank cases at both limits")
