# Private copies let the tests record which sampler CMRSS actually used.
draw_sums <- fastRI::sample_rank_sums
draw_matrix <- fastRI::complete_randomization_batches
draw_cmrss <- CMRSS:::null_stats_cre

matrix_sums <- function(digits, n, m, nperm) {
  draw <- draw_matrix(n, m, nperm, batch_size = 1000L, sampler = "cpp")
  sums <- matrix(0, nperm, ncol(digits))
  done <- 0L
  while (done < nperm) {
    part <- crossprod(draw(), digits)
    sums[done + seq_len(nrow(part)), ] <- part
    done <- done + nrow(part)
  }
  sums
}

# Restrict this experiment to the four unscaled Stephenson scores.
# Each assignment must contribute to every score in the same row.
public_null <- function(n, m, methods.list, nperm, Z.perm = NULL, engine) {
  stopifnot(is.null(Z.perm), nperm > 0, engine %in% c("matrix", "direct"))
  scores <- lapply(methods.list, function(method) {
    stopifnot(method$name == "Stephenson", !isTRUE(method$scale))
    CMRSS:::whole_rank_score(n, method)
  })
  digits <- do.call(cbind, lapply(scores, unclass))
  if (engine == "matrix") {
    sums <- matrix_sums(digits, n, m, nperm)
  } else {
    # With complete randomization we need only the observed arm sizes.
    sums <- draw_sums(digits, rep(1:0, c(m, n - m)), nperm)
  }

  # The largest scores occupy several columns. Carry digits separately
  # for each score before CMRSS sorts the sums and identifies ties.
  group <- rep(seq_along(scores), vapply(scores, ncol, integer(1)))
  lapply(seq_along(scores), function(j) {
    parts <- sums[, group == j, drop = FALSE]
    values <- RIQITE:::new_whole(RIQITE:::whole_carry(parts))
    CMRSS:::whole_null(values, scores[[j]])
  })
}

public_analysis <- function(data, B, engine, quantile = 0.95, limits = NULL,
                            min_p = NULL, share = NULL, observed = NULL) {
  stopifnot(engine %in% c("native", "cmrss", "matrix", "direct"))
  stopifnot(is.null(limits) || (engine != "native" && is.function(limits)))
  stopifnot(is.null(min_p) || (engine != "native" && is.function(min_p)))
  stopifnot(is.null(share) || (!is.null(min_p) && is.function(share)))
  stopifnot(is.null(observed) || (!is.null(min_p) && is.function(observed)))
  run <- CMRSS::cmrss
  counts <- side_p <- seconds <- numeric()
  if (engine != "native") {
    # cmrss() has no sampler argument. Redirect just the calls leading
    # to null_stats_cre() without modifying any package namespace.
    ns <- asNamespace("CMRSS")
    scope <- new.env(parent = ns)
    for (name in c("cmrss", "cmrss_test", "comb_p_val_cre",
                   "com_conf_quant_larger_cre", "com_conf_quant_larger_trt")) {
      fun <- get(name, envir = ns)
      if (name == "com_conf_quant_larger_trt" && !is.null(limits)) {
        fun <- limits
      }
      environment(fun) <- scope
      scope[[name]] <- fun
    }
    # Both the combined test and the confidence limits call this function.
    if (!is.null(min_p)) {
      environment(min_p) <- scope
      scope$min_p_multiple_rank_sum <- min_p
    }
    if (!is.null(share)) {
      scope$whole_share_at_least <- share
    }
    if (!is.null(observed)) {
      scope$joint_observed <- observed
    }
    combined <- scope$comb_p_val_cre
    scope$comb_p_val_cre <- function(...) {
      p <- combined(...)
      side_p <<- c(side_p, p)
      p
    }
    scope$null_stats_cre <- function(n, m, ...) {
      counts <<- c(counts, m)
      start <- proc.time()[["elapsed"]]
      null <- if (engine == "cmrss") {
        draw_cmrss(n, m, ...)
      } else {
        public_null(n, m, ..., engine = engine)
      }
      seconds <<- c(seconds, proc.time()[["elapsed"]] - start)
      null
    }
    run <- scope$cmrss
  }
  fit <- run(y ~ z, data = data, quantile = quantile, c = 0, set = "all",
             scores = "stephenson", s = c(2, 6, 10, 30), nperm = B,
             alpha = 0.05, tol = 0.01)
  list(fit = fit, counts = counts, side_p = side_p, seconds = seconds)
}
