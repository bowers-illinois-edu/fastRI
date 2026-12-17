# Isolated experiment for CMRSS 0.2.26. Both samplers feed the same
# CMRSS functions. No package namespace or solver settings change.
draw_blocks <- fastRI::blocked_randomization_batches

score_batch <- function(batch, score, Z, block, methods, design) {
  # CMRSS uses the within-block treated counts as its default weights.
  score(Z, block, methods, weight = design$mb, block.sum = design,
        Z.perm = batch)
}

blocked_null <- function(Z, block, methods, combination, nperm, batch_size,
                         sampler, Z.perm = NULL) {
  design <- CMRSS::summary_block(Z, block)
  score <- switch(as.character(combination),
                  "1" = CMRSS:::com_null_dist_block,
                  "2" = CMRSS:::com_null_dist_block_stratum,
                  stop("Unknown combination method."))
  if (!is.null(Z.perm)) {
    nperm <- ncol(Z.perm)
    draw <- fastRI::assignment_batches(Z.perm, batch_size)
  } else if (sampler == "CMRSS") {
    # Retain CMRSS's cache of combinations across batches.
    cache <- new.env(parent = emptyenv())
    draw <- function(size) {
      CMRSS:::.generate_Z_chunk_block(design$units.block, design$mb,
                                      length(Z), size, cache)
    }
  } else {
    draw <- draw_blocks(Z, block, nperm, batch_size,
                        storage = "integer", sampler = sampler)
  }

  null <- numeric(nperm)
  for (start in seq.int(1L, nperm, by = batch_size)) {
    size <- min(batch_size, nperm - start + 1L)
    batch <- draw(size)
    stopifnot(ncol(batch) == size)
    null[start - 1L + seq_len(size)] <- score_batch(
      batch, score, Z, block, methods, design
    )
  }
  null
}

# This comparison covers quantiles with a treated-only test on both
# sides. As in cmrss(), k indexes effects among all units.
blocked_analysis <- function(Z, Y, block, methods, combination, k, c,
                             alpha, tol, nperm, batch_size, sampler,
                             Z.perm = NULL) {
  stopifnot(k > max(sum(Z), sum(1 - Z)), k <= length(Z))
  # Relabel supplied draws for the controls. With fresh sampling, draw
  # separately for each label and again for the confidence limits.
  control_draws <- if (is.null(Z.perm)) { NULL } else { 1L - Z.perm }
  test_side <- function(z, y, draws) {
    null <- blocked_null(z, block, methods, combination, nperm,
                         batch_size, sampler, draws)
    test <- CMRSS::pval_comb_block(
      z, y, k = k - sum(1 - z), c = c, block = block,
      methods.list.all = methods, stat.null = null,
      opt.method = "ILP_highs", comb.method = combination
    )
    list(test = test, test.null = null)
  }
  add_limits <- function(side, z, y, draws) {
    side$limit.null <- blocked_null(z, block, methods, combination, nperm,
                                    batch_size, sampler, draws)
    side$lower <- CMRSS::com_block_conf_quant_larger(
      z, y, block, set = "treat", methods.list.all = methods,
      stat.null = side$limit.null, opt.method = "ILP_highs",
      comb.method = combination, alpha = alpha / 2, tol = tol
    )
    side
  }

  tr <- test_side(Z, Y, Z.perm)
  co <- test_side(1 - Z, -Y, control_draws)
  tr <- add_limits(tr, Z, Y, Z.perm)
  co <- add_limits(co, 1 - Z, -Y, control_draws)
  p <- min(1, 2 * min(tr$test[["p.value"]], co$test[["p.value"]]))
  list(treat = tr, control = co, p.value = p, lower = sort(c(tr$lower, co$lower)))
}
