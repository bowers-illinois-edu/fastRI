# Isolated comparison with a frozen copy of riposte's December 14 draft.
# Do not install these functions in either package.
source("dev/riposte-sums/direct.R")
source("dev/riposte-sums/huber-blocks.R")
joint_draw <- getNativeSymbolInfo("joint_draw", huber_dll)
cov_native <- getNativeSymbolInfo("exact_covariance", huber_dll)
eval_native <- getNativeSymbolInfo("exact_evaluate", huber_dll)
draft <- new.env(parent = asNamespace("riposte"))
for (file in c("exact-outcomes.R", "exact-scores.R", "exact-sums.R", "exact-quadratic.R")) {
  sys.source(file.path(Sys.getenv("RIPOSTE_EXACT_SOURCE"), file), envir = draft)
}

# Reading a slice of a bigq vector decodes the whole vector. Give
# riposte one block at a time and restore the original observation order.
joint_scores <- function(y, z, block, decimals) {
  recorded <- as.character(draft$riposte_exact_outcomes(y, decimals)$value)
  groups <- fastRI:::assignment_blocks(z, block)
  pieces <- lapply(groups, function(i) {
    draft$riposte_exact_scores(gmp::as.bigq(recorded[i]), y[i], rep(1L, length(i)))
  })
  original <- order(unlist(groups, use.names = FALSE))
  scores <- lapply(names(pieces[[1]]), function(name) {
    do.call(c, unname(lapply(pieces, "[[", name)))[original]
  })
  names(scores) <- names(pieces[[1]])
  scores
}

joint_prepare <- function(scores, z, block) {
  stopifnot(identical(names(scores), c("raw", "rank", "mean_dist",
                                      "mean_rank_dist", "max_dist", "huber")))
  h <- prepare_huber_blocks(scores$huber, z, block)
  fastRI:::check_sampling_method(any(h$counts > 0 & h$counts < h$sizes))
  rows <- unlist(fastRI:::assignment_blocks(z, block), use.names = FALSE)
  five <- prepare_parts(scores[1:5], z)
  observed <- crossprod(z, five$parts)
  five$parts <- t(five$parts[rows, , drop = FALSE])
  list(h = h, five = five, rows = rows, observed = observed)
}

draw_six <- function(plan, B, batch_size, replay) {
  stopifnot(B > 0, B == trunc(B), batch_size >= 1, batch_size == trunc(batch_size))
  h <- plan$h
  five <- plan$five
  sizes <- pmin(batch_size, B - seq.int(1L, B, by = batch_size) + 1L)
  first <- vector("list", length(sizes))
  last <- vector("list", length(sizes))
  counts <- integer(length(sizes))
  if (replay) {
    # Benchmark control only. Replay the identical stream for Huber.
    # The first five use fastRI's sampler on the same preordered scores.
    initial <- .GlobalEnv$.Random.seed
    for (j in seq_along(sizes)) {
      first[[j]] <- .Call(fastRI:::C_assignment_batch, plan$rows, h$sizes,
                          h$counts, as.integer(sizes[j]), FALSE, five$parts)
    }
    after <- .GlobalEnv$.Random.seed
    assign(".Random.seed", initial, envir = .GlobalEnv)
    huber <- huber_totals(h, B, batch_size)
    stopifnot(identical(.GlobalEnv$.Random.seed, after))
  } else {
    for (j in seq_along(sizes)) {
      observed <- if (j == 1L) { h$observed } else { NULL }
      out <- .Call(joint_draw, h$parts, h$sizes, h$counts, h$widths,
                   h$shifts, h$denominators, observed, sizes[j], h$chars, five$parts)
      first[[j]] <- out[[1]]
      last[[j]] <- gmp::as.bigz(out[[2]])
      counts[j] <- out[[3]]
    }
    huber <- do.call(c, last)
  }
  # Prepend the observed assignment exactly once. Keep every random
  # recurrence because it contributes to the Monte Carlo distribution.
  totals <- restore_numerators(five, rbind(plan$observed, do.call(rbind, first)))
  sums <- Map(function(num, den) { list(num = num, den = den) }, totals, five$denominators)
  names(sums) <- names(five$denominators)
  sums$huber <- list(num = huber, den = h$common)
  list(sums = sums, counts = if (replay) { NULL } else { counts })
}

joint_cov <- function(scores, z, block) {
  # Independent blocks contribute additively to the null covariance.
  # Slice the exact fraction strings once per block for the same reason
  # as in joint_scores(). Keep riposte's covariance and retention rule.
  values <- lapply(scores, as.character)
  groups <- fastRI:::assignment_blocks(z, block)
  addends <- lapply(groups, function(i) {
    local <- lapply(values, function(v) { gmp::as.bigq(v[i]) })
    draft$riposte_exact_cov(local, rep(1L, length(i)), z[i])
  })
  Reduce("+", addends)
}

cpp_covariance <- function(scores, z, block) {
  groups <- fastRI:::assignment_blocks(z, block)
  rows <- unlist(groups, use.names = FALSE)
  counts <- vapply(groups, function(i) { as.integer(sum(z[i])) }, integer(1))
  # Use the same block order as the sampler. Convert each entire column
  # once because each slice of a bigq vector decodes all its entries.
  values <- lapply(scores, function(x) { as.character(x)[rows] })
  result <- .Call(cov_native, values, lengths(groups), counts)
  gmp::matrix.bigq(gmp::as.bigq(result), length(scores), length(scores))
}

cpp_quadratic <- function(nums, weights) {
  values <- lapply(nums, as.character, b = 16L)
  gmp::as.bigz(.Call(eval_native, values, as.character(weights, b = 16L)))
}

cpp_quadratic_batches <- function(nums, weights, size) {
  n <- length(nums[[1]])
  stopifnot(length(size) == 1L, is.finite(size), size >= 1, size == trunc(size),
            all(lengths(nums) == n))
  if (size >= n) {
    return(cpp_quadratic(nums, weights))
  }
  # Slice before converting to hexadecimal. Weights are shared by all
  # assignments, including the observed one at the start of row one.
  parts <- lapply(seq.int(1L, n, by = size), function(first) {
    rows <- seq.int(first, min(n, first + size - 1))
    cpp_quadratic(lapply(nums, function(x) { x[rows] }), weights)
  })
  # Rank only after joining all numerators. A value in the last batch
  # can tie the observed statistic or exceed it.
  do.call(c, parts)
}

joint_quadratic <- function(sums, scores, z, block, cpp_cov = FALSE, cpp_eval = FALSE,
                            eval_batch = NULL) {
  covariance <- if (cpp_cov) {
    cpp_covariance(scores, z, block)
  } else {
    joint_cov(scores, z, block)
  }
  kept <- draft$riposte_exact_keep(covariance)
  if (!length(kept)) {
    stop("No representation varies under this design.")
  }
  inverse <- gmp::solve.bigq(covariance[kept, kept])
  selected <- sums[kept]
  # As in riposte_exact_quadratic(), absorb both score denominators
  # into the weights. Symmetry lets us use each off-diagonal term twice.
  pairs <- which(lower.tri(matrix(0, length(kept), length(kept)), diag = TRUE),
                 arr.ind = TRUE)
  weights <- lapply(seq_len(nrow(pairs)), function(i) {
    a <- pairs[i, 1]
    b <- pairs[i, 2]
    multiplier <- if (a == b) { 1L } else { 2L }
    inverse[a, b] * multiplier / gmp::as.bigq(selected[[a]]$den * selected[[b]]$den)
  })
  den <- common_denominator(do.call(c, lapply(weights, gmp::denominator)))
  num <- gmp::as.bigz(0)
  if (cpp_eval) {
    integers <- lapply(weights, function(w) { c(gmp::numerator(w * den)) })
    nums <- lapply(selected, "[[", "num")
    weights_z <- do.call(c, integers)
    num <- if (is.null(eval_batch)) {
      cpp_quadratic(nums, weights_z)
    } else {
      cpp_quadratic_batches(nums, weights_z, eval_batch)
    }
  } else {
    for (i in seq_len(nrow(pairs))) {
      a <- pairs[i, 1]
      b <- pairs[i, 2]
      # Drop the 1 by 1 matrix dimensions inherited from the inverse.
      weight <- c(gmp::numerator(weights[[i]] * den))
      num <- num + selected[[a]]$num * selected[[b]]$num * weight
    }
  }
  list(kept = names(selected), num = num, den = den)
}

joint_combine <- function(sums, scores, z, block, alternative = "two.sided", rule = "midp",
                          cpp_cov = FALSE, cpp_eval = FALSE, eval_batch = NULL) {
  start <- Sys.time()
  kept <- character()
  q <- NULL
  if (alternative == "two.sided") {
    q <- joint_quadratic(sums, scores, z, block, cpp_cov, cpp_eval, eval_batch)
    kept <- q$kept
  }
  ranked <- Sys.time()
  p <- integer_shares(lapply(sums, "[[", "num"), alternative, rule)
  if (!is.null(q)) {
    p <- cbind(p, quadratic = draft$riposte_exact_p(q$num, rule))
  }
  minima <- apply(p, 1, min)
  # The outer comparison always gives ties full weight.
  combined <- rank(minima, ties.method = "max") / length(minima)
  list(kept = kept, quadratic = q, components = p, combined = combined,
       p.value = combined[1], q_time = as.numeric(difftime(ranked, start, units = "secs")))
}

joint_minp <- function(y, z, block, B, batch_size = 128L, decimals = NULL,
                       alternative = "two.sided", rule = "midp", replay = FALSE,
                       cpp_cov = FALSE, cpp_eval = FALSE, eval_batch = NULL) {
  start <- Sys.time()
  scores <- joint_scores(y, z, block, decimals)
  scored <- Sys.time()
  plan <- joint_prepare(scores, z, block)
  ready <- Sys.time()
  draws <- draw_six(plan, B, batch_size, replay)
  sampled <- Sys.time()
  result <- joint_combine(draws$sums, scores, z, block, alternative, rule,
                          cpp_cov, cpp_eval, eval_batch)
  end <- Sys.time()
  elapsed <- function(a, b) { as.numeric(difftime(a, b, units = "secs")) }
  result$times <- data.frame(scores = elapsed(scored, start), prepare = elapsed(ready, scored),
                             draw_sum = elapsed(sampled, ready), quadratic = result$q_time,
                             pvalues = elapsed(end, sampled) - result$q_time,
                             total = elapsed(end, start))
  result$sums <- draws$sums
  result$draws_per_call <- draws$counts
  result
}
