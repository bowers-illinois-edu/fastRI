# Same custom statistic and data as trial.R. Time generation and the
# full test in the same call. Construct the common declaration before timing.
library(ri2)
library(randomizr)
source("R/complete-randomization.R")
source("R/blocked-randomization.R")
source("dev/outcome-tests/subsets.R")
source("dev/ri2-benchmark/check-generators.R")
use_integer <- "--integer" %in% commandArgs(TRUE)
storage <- if (use_integer) { "integer" } else { "double" }
n <- 1000L
data <- data.frame(Z = rep(c(0, 1), n / 2), Y = sqrt(seq_len(n)))
difference <- function(d) {
  median(d$Y[d$Z == 1]) - median(d$Y[d$Z == 0])
}

trial <- function(method, design, block, declaration, B, seed, verify) {
  # Request a single matrix from every method so scoring is identical.
  # Exclude checks, compilation and collection of the previous run's garbage.
  invisible(gc())
  set.seed(seed)
  start <- proc.time()[["elapsed"]]
  Z <- switch(method,
    randomizr = obtain_permutation_matrix(declaration, maximum_permutations = B),
    fastRI = blocked_randomization_batches(data$Z, block, B, B, storage = storage)(),
    prototype = subset_batches(data$Z, block, B, B)()
  )
  # Include conversion time for the prototype. Both R interfaces
  # supply integers directly in the integer comparison.
  if (use_integer && !is.integer(Z)) {
    storage.mode(Z) <- "integer"
  }
  generated <- proc.time()[["elapsed"]] - start
  fit <- conduct_ri(test_function = difference, outcome = "Y", data = data,
                    declaration = declaration, sims = B, p = "upper",
                    permutation_matrix = Z)
  p <- summary(fit)$upper_p_value
  elapsed <- proc.time()[["elapsed"]] - start
  state <- .GlobalEnv$.Random.seed
  check_draws(Z, block, B)
  check_fit(fit, p, Z, data)
  if (use_integer) {
    check_all_scores(fit, p, Z, data)
  }
  if (method == "randomizr" && verify) {
    check_default(fit, declaration, data, difference, seed, B, state)
  }
  data.frame(design, draws = B, seed, method, generated, elapsed, p,
             storage = typeof(Z), matrix_bytes = as.numeric(object.size(Z)))
}

cat("design,draws,seed,method,generated,elapsed,p,storage,matrix_bytes\n")
widths <- c(complete = 1000L, blocked = 50L, pairs = 2L)
for (design in names(widths)) {
  width <- widths[[design]]
  block <- rep(seq_len(n / width), each = width)
  methods <- c("randomizr", "fastRI", "prototype")
  if (design == "complete") {
    declaration <- declare_ra(N = n, m = n/2)
  } else {
    declaration <- declare_ra(blocks = block, block_m = rep(width/2, n/width))
  }
  # randomizr would list assignments for a small design.
  stopifnot(obtain_num_permutations(declaration) > 10000)
  for (method in methods) {
    invisible(trial(method, design, block, declaration, 100L, 700L, TRUE))
  }
  for (B in c(1000L, 10000L)) {
    for (seed in 701:703) {
      for (method in methods) {
        result <- trial(method, design, block, declaration, B, seed, seed == 701)
        write.table(result, sep = ",", col.names = FALSE, row.names = FALSE, quote = FALSE)
        flush(stdout())
      }
      methods <- c(methods[-1], methods[1])
    }
  }
}
