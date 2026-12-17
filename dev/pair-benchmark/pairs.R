# Bind copies of fastRI's R functions to the experimental DLL. Keep the
# installed namespace intact so the tests can use both implementations.
pair_api <- local({
  ns <- asNamespace("fastRI")
  api <- new.env(parent = ns)
  dll <- dyn.load(Sys.getenv("PAIR_LIB"))
  api$C_assignment_batch <- getNativeSymbolInfo("pair_batch", PACKAGE = dll)
  for (name in c("compiled_batches", "complete_randomization_batches",
                 "blocked_randomization_batches", "sample_rank_sums")) {
    fn <- get(name, envir = ns, inherits = FALSE)
    environment(fn) <- api
    api[[name]] <- fn
  }
  api
})

pair_batches <- function(z, strata, nperm, batch_size, storage) {
  pair_api$blocked_randomization_batches(z, strata, nperm, batch_size,
                                         storage, sampler = "cpp")
}

pair_sums <- pair_api$sample_rank_sums
