# Keep the conversion in an isolated shared library. Check original
# scores first so that reducing the spacing cannot mask an invalid input.
native <- dyn.load(paste0("spacing", .Platform$dynlib.ext))
reduce <- getNativeSymbolInfo("compress_blocks", native)

compress_scores <- function(score, treatment, strata = NULL) {
  n <- length(treatment)
  if (!is.numeric(score) || is.object(score) || !is.null(dim(score)) ||
      length(score) != n || n > .Machine$integer.max) {
    stop("Supply one numeric score per unit.")
  }
  if (is.null(strata)) { strata <- rep.int(1L, n) }
  blocks <- fastRI:::assignment_blocks(treatment, strata)
  fastRI:::check_exact_scores(matrix(as.double(score), ncol = 1L), sum(treatment))
  counts <- vapply(blocks, function(i) { as.integer(sum(treatment[i])) }, integer(1))
  out <- .Call(reduce, as.double(score), blocks, counts)
  list(scores = out[[1]], spacing = out[[2]])
}

compressed_tail <- function(score, treatment, strata = NULL, lower.tail = FALSE, ...) {
  reduced <- compress_scores(score, treatment, strata)
  fastRI:::.exact_linear_tail(reduced$scores, treatment, strata, lower.tail,
                              diagnostics = TRUE, ...)
}
