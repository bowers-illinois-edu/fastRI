source("spacing.R")
trial <- dyn.load(paste0("trial", .Platform$dynlib.ext))
probe <- getNativeSymbolInfo("trial_tail", trial)

switch_tail <- function(y, z, strata = NULL, lower = FALSE, at = 64L,
                        budget = 2^21, limit = 100000L) {
  stopifnot(length(at) == 1L, at >= -1, at <= .Machine$integer.max, at == floor(at))
  if (is.null(strata)) { strata <- rep.int(1L, length(y)) }
  scores <- compress_scores(y, z, strata)$scores
  if (lower) { scores <- -scores }
  target <- sum(scores[as.logical(z)])
  b <- fastRI:::assignment_blocks(z, strata)
  counts <- vapply(b, function(i) { as.integer(sum(z[i])) }, integer(1))
  result <- .Call(probe, scores[unlist(b, use.names = FALSE)], lengths(b, use.names = FALSE),
                  counts, target, as.integer(limit), as.integer(budget), as.integer(at))
  names(result) <- c("p", "bytes", "peak", "moves", "transferred")
  as.list(result)
}

narrow_tail <- function(y, z, strata = NULL, lower = FALSE,
                        budget = 2^21, limit = 100000L) {
  switch_tail(y, z, strata, lower, at = -1L, budget = budget, limit = limit)
}
