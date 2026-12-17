# cmrss() reports only the combined p-value. Replay both tests outside
# the timing and memory measurements so we can check each side too.
args <- commandArgs(TRUE)
folder <- args[1]
seed <- as.integer(args[2])
read_result <- function(method) {
  readRDS(file.path(folder, paste0(seed, "-", method, ".rds")))
}
current <- read_result("current-cmrss")
revised <- read_result("revised-cmrss")
stopifnot(identical(current$test, revised$test),
          identical(current$bounds, revised$bounds),
          identical(current$state, revised$state))

set.seed(314)
z <- as.numeric(1:500 %in% sample.int(500L, 250L))
y <- rnorm(500L) + z
methods_used <- lapply(c(2, 6, 10, 30), function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
set.seed(seed)
sides <- c(CMRSS::comb_p_val_cre(z, y, 475, 0, methods_used, nperm = 10000L),
           CMRSS::comb_p_val_cre(1 - z, -y, 475, 0, methods_used, nperm = 10000L))
stopifnot(identical(sides, revised$side_p),
          identical(min(1, 2 * min(sides)), current$test$p.value))
cat("One-sided p-values for seed", seed, "are", sides, "\n")
