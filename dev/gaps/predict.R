source("spacing.R")
trial <- dyn.load(paste0("trial", .Platform$dynlib.ext))
probe <- getNativeSymbolInfo("trial_tail", trial)
methods <- c("map", "full", "small")

# Compile settings once for each rule. The timed C++ call includes
# computing the predictors from scratch and making the choice.
settings <- function(rule) {
  if (is.character(rule)) {
    stopifnot(length(rule) == 1L, rule %in% methods)
    return(c(match(rule, methods), 0, 0, 0))
  }
  stopifnot(length(rule) == 3L, all(rule >= 0))
  c(0, as.double(rule))
}

predict_tail <- function(y, z, strata = NULL, lower = FALSE, rule = "small",
                         budget = 2^21, limit = 100000L) {
  compute(y, z, strata, lower, settings(rule), budget, limit)
}

compute <- function(y, z, strata, lower, config, budget, limit = 100000L) {
  if (is.null(strata)) { strata <- rep.int(1L, length(y)) }
  scores <- compress_scores(y, z, strata)$scores
  if (lower) { scores <- -scores }
  b <- fastRI:::assignment_blocks(z, strata)
  counts <- vapply(b, function(i) { as.integer(sum(z[i])) }, integer(1))
  out <- .Call(probe, scores[unlist(b, use.names = FALSE)], lengths(b, use.names = FALSE),
               counts, sum(scores[as.logical(z)]), as.integer(limit), as.integer(budget), config)
  list(p = out[1], bytes = out[2], method = c("none", methods)[1 + out[3]],
       gap = out[4], full = out[5], small = out[6], peak = out[7])
}
