source("R/assignment-batches.R")
source("R/complete-randomization.R")

# Benchmark only the four whole-number Stephenson scores used below.
# Keep the draws aligned and let CMRSS order each score's pooled sums.
from_fastperm <- function(n, m, methods.list, nperm, Z.perm = NULL, chunk_size) {
  stopifnot(is.null(Z.perm))
  next_batch <- complete_randomization_batches(n, m, nperm, batch_size = chunk_size)
  scores <- lapply(methods.list, function(method) {
    CMRSS:::whole_rank_score(n, method)
  })
  pieces <- vector("list", ceiling(nperm / chunk_size))
  for (i in seq_along(pieces)) {
    z <- next_batch()
    pieces[[i]] <- lapply(scores, function(score) { RIQITE::whole_sums(z, score) })
    # Release the previous matrix before creating the next one.
    z <- NULL
  }
  lapply(seq_along(scores), function(j) {
    sums <- lapply(pieces, function(piece) { piece[[j]] })
    CMRSS:::whole_null(do.call(c, sums), scores[[j]])
  })
}

# The public cmrss() has no generator argument. Give copies of the
# calling functions a private environment with the alternative source of
# sums. Leave the installed package and its namespace untouched.
analysis_function <- function(method, size) {
  if (method == "native") {
    return(CMRSS::cmrss)
  }
  stopifnot(method == "fastperm")
  ns <- asNamespace("CMRSS")
  scope <- new.env(parent = ns)
  for (name in c("cmrss", "cmrss_test", "comb_p_val_cre",
                 "com_conf_quant_larger_cre", "com_conf_quant_larger_trt")) {
    fun <- get(name, envir = ns)
    environment(fun) <- scope
    scope[[name]] <- fun
  }
  scope$calls <- 0L
  scope$null_stats_cre <- function(...) {
    scope$calls <- scope$calls + 1L
    from_fastperm(..., chunk_size = size)
  }
  scope$cmrss
}

example_data <- function(n) {
  set.seed(314)
  z <- as.numeric(seq_len(n) %in% sample.int(n, n / 2))
  data.frame(z = z, y = rnorm(n) + z)
}

analyze <- function(n, draws, method, size) {
  seed <- .Random.seed
  data <- example_data(n)
  assign(".Random.seed", seed, envir = .GlobalEnv)
  run <- analysis_function(method, size)
  fit <- run(y ~ z, data = data, quantile = 0.95, c = 0, set = "all",
      scores = "stephenson", s = c(2, 6, 10, 30), nperm = draws)
  # The test and the confidence limits each need both treatment labels.
  if (method == "fastperm") {
    stopifnot(environment(run)$calls == 4L)
  }
  fit
}
