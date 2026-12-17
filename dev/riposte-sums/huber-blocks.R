# The package supplies the block order, randomization and exact digit
# bounds. Keep the experimental code and GMP dependency outside fastRI.
huber_dll <- dyn.load(file.path(Sys.getenv("HUBER_WORK"),
                                paste0("huber", .Platform$dynlib.ext)))
huber_draw <- getNativeSymbolInfo("huber_draw", huber_dll)

prepare_huber_blocks <- function(h, z, block, shared = FALSE) {
  stopifnot(gmp::is.bigq(h), length(h) == length(z))
  groups <- fastRI:::assignment_blocks(z, block)
  sizes <- lengths(groups, use.names = FALSE)
  counts <- vapply(groups, function(i) { as.integer(sum(z[i])) }, integer(1))
  # Both methods traverse units in sampling order. Only the number of
  # separate denominators changes. Repeated h[i] decodes the entire
  # bigq vector each time, so split exact fraction strings instead.
  chunks <- if (shared) { list(unlist(groups, use.names = FALSE)) } else { groups }
  fractions <- as.character(h)
  local <- lapply(chunks, function(i) {
    plan <- prepare_parts(list(huber = gmp::as.bigq(fractions[i])), z[i])
    list(parts = as.vector(t(plan$parts)), width = ncol(plan$parts),
         observed = as.vector(crossprod(z[i], plan$parts)),
         denominator = plan$denominators[[1]],
         shift = as.integer(gmp::sizeinbase(plan$base, 2) - 1L))
  })
  flatten <- function(key) {
    unlist(lapply(local, "[[", key), use.names = FALSE)
  }
  d <- do.call(c, unname(lapply(local, "[[", "denominator")))
  common <- common_denominator(d)
  widths <- flatten("width")
  # A column total needs at most 53 bits. Reserve another 32 bits
  # for adding at most 2^31 blocks, plus space for sign, 0x and NUL.
  bits <- gmp::sizeinbase(common, 2) + 53 * max(widths) + 32
  list(parts = flatten("parts"), sizes = sizes, counts = counts,
       widths = widths, shifts = flatten("shift"), denominators = as.character(d),
       common = common, observed = flatten("observed"), chars = ceiling(bits / 4) + 4)
}

huber_totals <- function(plan, B, batch_size) {
  stopifnot(B >= 0, B == trunc(B), batch_size >= 1, batch_size == trunc(batch_size))
  fastRI:::check_sampling_method(any(plan$counts > 0 & plan$counts < plan$sizes))
  # Never store the full draws-by-blocks matrix. Keep one numerator
  # per draw for ordering, all with the same positive denominator.
  batches <- vector("list", max(1, ceiling(B / batch_size)))
  for (j in seq_along(batches)) {
    count <- min(B, batch_size)
    observed <- if (j == 1) { plan$observed } else { NULL }
    hex <- .Call(huber_draw, plan$parts, plan$sizes, plan$counts, plan$widths,
                 plan$shifts, plan$denominators, observed, count, plan$chars)
    batches[[j]] <- gmp::as.bigz(hex)
    B <- B - count
  }
  do.call(c, batches)
}

huber_by_block <- function(h, z, block, B, batch_size) {
  plan <- prepare_huber_blocks(h, z, block)
  gmp::as.bigq(huber_totals(plan, B, batch_size), plan$common)
}
