# Compare the same draws as they arrive, without storing the full study.
source("dev/block-benchmark/test-storage.R")

compare_streams <- function(n, seed, first_method) {
  block <- rep(seq_len(n / 50), each = 50)
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  size <- 1e6 / n
  methods <- c("fastperm", "RItools")
  order <- c(first_method, setdiff(methods, first_method))
  elapsed <- numeric()
  state <- generators <- batches <- list()
  for (method in order) {
    set.seed(seed)
    elapsed[method] <- system.time({
      generators[[method]] <- existing_generator(method, block, z, 10000, size)
    })[["elapsed"]]
    state[[method]] <- .Random.seed
  }
  times <- list()
  for (total in seq(size, 10000, by = size)) {
    for (method in order) {
      # Each generator resumes its own stream. Time only the generator.
      assign(".Random.seed", state[[method]], envir = .GlobalEnv)
      start <- proc.time()[["elapsed"]]
      batches[[method]] <- generators[[method]](size)
      elapsed[method] <- elapsed[method] + (proc.time()[["elapsed"]] - start)
      state[[method]] <- .Random.seed
    }
    stopifnot(identical(batches$fastperm, batches$RItools),
              identical(state$fastperm, state$RItools))
    if (total %in% c(1000, 10000)) {
      times[[as.character(total)]] <- data.frame(
        n, draws = total, seed, first_method,
        fastperm = elapsed[["fastperm"]], RItools = elapsed[["RItools"]])
      print(times[[as.character(total)]])
    }
    order <- rev(order)
  }
  do.call(rbind, times)
}

args <- commandArgs(trailingOnly = TRUE)
n <- as.numeric(args[1])
x <- compare_streams(n, 901, "fastperm")
y <- compare_streams(n, 902, "RItools")
write.csv(rbind(x, y), paste0("stream-", args[1], ".csv"), row.names = FALSE)
cat("finished\n")
