source("spacing.R")
trial <- dyn.load(paste0("trial", .Platform$dynlib.ext))
probe <- getNativeSymbolInfo("trial_tail", trial)

# Parts per million let us test equality without rounding a fraction.
occupancy <- function(y, z, strata = NULL, lower = FALSE, ppm = 0, at = 0,
                      narrow = TRUE, budget = 2^21, limit = 100000L) {
  stopifnot(ppm >= 0, ppm <= 1e6, at >= 0, at <= .Machine$integer.max,
            ppm == floor(ppm), at == floor(at), at == 0 || ppm == 0)
  if (is.null(strata)) { strata <- rep.int(1L, length(y)) }
  scores <- compress_scores(y, z, strata)$scores
  if (lower) { scores <- -scores }
  target <- sum(scores[as.logical(z)])
  b <- fastRI:::assignment_blocks(z, strata)
  counts <- vapply(b, function(i) { as.integer(sum(z[i])) }, integer(1))
  result <- .Call(probe, scores[unlist(b, use.names = FALSE)], lengths(b, use.names = FALSE),
                  counts, target, as.integer(limit), as.integer(budget),
                  as.integer(c(at, ppm, narrow)))
  names(result) <- c("p", "bytes", "peak", "moves", "transferred", "cells", "trigger", "layer")
  as.list(result)
}
