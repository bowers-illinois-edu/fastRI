# Record batch widths at generation and scoring in a private environment.
observe <- function() {
  scope <- new.env(parent = globalenv())
  sys.source("dev/cmrss-benchmark/blocked.R", envir = scope)
  expect_identical(scope$draw_blocks, fastRI::blocked_randomization_batches)
  scope$draw_blocks <- function(treatment, strata, nperm, batch_size, storage, sampler) {
    scope$labels <- c(scope$labels, list(treatment))
    scope$used <- c(scope$used, sampler)
    next_batch <- fastRI::blocked_randomization_batches(
      treatment, strata, nperm, batch_size, storage, sampler
    )
    function(k = batch_size) {
      batch <- next_batch(k)
      if (!is.null(batch)) {
        expect_type(batch, "integer")
        # Matching widths alone would allow storing all batches before scoring.
        scope$steps <- c(scope$steps, "draw")
        scope$widths <- c(scope$widths, ncol(batch))
      }
      batch
    }
  }
  score <- scope$score_batch
  scope$score_batch <- function(batch, ...) {
    scope$steps <- c(scope$steps, "score")
    scope$scored <- c(scope$scored, ncol(batch))
    score(batch, ...)
  }
  scope
}
