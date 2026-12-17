# The worker saves one ordered vector of sums for every full test.
# Check each tail again and verify the complement relation before
# discarding those larger files. Run next to times.csv on each machine.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(63)
scores <- 3L - sample.int(5, 10000, replace = TRUE)
d <- read.csv("times.csv")
stopifnot(nrow(d) == 108)
read_draws <- function(m, B, seed, method) {
  file <- paste(m, B, seed, method, sep = "-")
  readRDS(file.path("draws", paste0(file, ".rds")))
}
for (i in seq_len(nrow(d))) {
  x <- d[i, ]
  observed <- sum(scores[seq_len(x$treated)])
  sums <- read_draws(x$treated, x$B, x$seed, x$method)[[1]]
  stopifnot(length(sums) == x$B, x$observed == observed,
            x$ties == sum(sums == observed), x$hits == sum(sums >= observed))
}
for (B in c(1000, 10000)) {
  for (seed in 901:906) {
    # The first 1,000 selected units are treated in one experiment
    # and controls in the other. Only compare the randomized sums.
    few <- read_draws(1000, B, seed, "cpp_smaller")
    many <- read_draws(9000, B, seed, "cpp_smaller")
    stopifnot(identical(few[[2]], many[[2]]),
              all(few[[1]] + many[[1]] == sum(scores)))
  }
}
cat("Verified 108 tails and 12 pairs of complementary sequences. Total score:",
    sum(scores), "\n")
