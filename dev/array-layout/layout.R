source("spacing.R")
dll <- dyn.load(paste0("small", .Platform$dynlib.ext))
full_tail <- fastRI:::.exact_linear_tail
# Keep the installed namespace intact. In a private copy of the R
# wrapper redirect just its .Call to the experimental shared library.
small_tail <- full_tail
bindings <- new.env(parent = environment(full_tail))
bindings$C_exact_linear_tail <- getNativeSymbolInfo("small_tail", dll)
environment(small_tail) <- bindings

evaluate <- function(d, layout, reduced, budget, lower = FALSE) {
  tail <- switch(layout, full = full_tail, small = small_tail, stop("Unknown layout"))
  y <- if (reduced) { compress_scores(d$y, d$z, d$b)$scores } else { d$y }
  tail(y, d$z, d$b, lower.tail = lower, max_array_bytes = budget, diagnostics = TRUE)
}
