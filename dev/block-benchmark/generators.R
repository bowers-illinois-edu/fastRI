# Source the existing generator definitions without installing packages.
source(Sys.getenv("RIPOSTE_SOURCE", "../riposte/R/rerandomize.R"))
source(Sys.getenv("RITOOLS_SOURCE", "../RItools/R/sigma_x_test.R"))
source(Sys.getenv("CMRSS_SOURCE", "../CMRSS_jake/R/CMRSS_SRE.R"))

source("R/assignment-batches.R")
source("R/complete-randomization.R")
source("R/blocked-randomization.R")

existing_generator <- function(method, block, z, draws, batch_size) {
  if (method == "fastperm") {
    next_batch <- blocked_randomization_batches(z, block, draws, batch_size)
    return(function(size) {
      stopifnot(size == batch_size)
      next_batch()
    })
  }
  if (method == "riposte") {
    return(riposte_draw_generator(z, block))
  }
  design <- summary_block(z, block)
  units <- design$units.block
  counts <- design$mb
  n <- length(z)
  if (method == "CMRSS") {
    cache <- new.env(parent = emptyenv())
    return(function(size) {
      .generate_Z_chunk_block(units, counts, n, size, combo_cache = cache)
    })
  }
  # RItools normally scores one column at a time. Here we collect
  # columns so each timing includes producing a matrix of the same shape.
  stopifnot(method == "RItools")
  function(size) {
    vapply(seq_len(size), function(i) {
      draw_within_stratum_z(units, counts, n)
    }, numeric(n))
  }
}
