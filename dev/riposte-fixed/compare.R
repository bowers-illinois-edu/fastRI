# Private adapter for riposte c6199d6. Keep score definitions, exact
# arithmetic and the minimum-p rule in riposte. Replace only the way
# we obtain treated sums from one common stream of assignments.
library(fastRI)
library(riposte)
stopifnot(as.character(packageVersion("riposte")) == "0.0.0.9018",
          as.character(packageVersion("fastRI")) == "0.0.0.9006")

# Encode the selected units in extra scores only in small untimed tests.
audit_scores <- function(n) {
  groups <- split(seq_len(n), (seq_len(n) - 1) %/% 32)
  lapply(groups, function(rows) {
    x <- numeric(n)
    x[rows] <- 2^(seq_along(rows) - 1)
    gmp::as.bigq(x)
  })
}

# Match riposte's default limit on entries in an assignment matrix.
# Use local copies of the functions. Never change a package namespace.
labels <- function(scores, z, block, B, batch) {
  scope <- new.env(parent = asNamespace("riposte"))
  sizes <- integer()
  pieces <- list()
  scope$riposte_draw_generator <- function(z, block) {
    blocked_randomization_batches(z, block, B, batch, "double", "cpp_smaller")
  }
  scope$riposte_exact_pieces <- function(s) {
    p <- riposte:::riposte_exact_pieces(s)
    pieces[[length(pieces) + 1L]] <<- p
    p
  }
  over <- riposte:::riposte_over_draws
  environment(over) <- scope
  scope$riposte_over_draws <- function(z, block, nresample, fun, draws) {
    over(z, block, nresample, function(G) {
      sizes <<- c(sizes, ncol(G))
      fun(G)
    }, draws = draws, entries = length(z) * batch)
  }
  calculate <- riposte:::riposte_exact_design_sums
  environment(calculate) <- scope
  sums <- calculate(scores, z, block, B)$sums
  list(sums = sums, max_batch = max(sizes), pieces = pieces)
}

# A signed piece has magnitude below 2^26. Summing these pieces in
# fastRI and putting them back together in riposte preserves exact ties.
direct <- function(scores, z, block, B, batch) {
  pieces <- unname(lapply(scores, riposte:::riposte_exact_pieces))
  matrix_scores <- do.call(cbind, lapply(pieces, "[[", "pieces"))
  observed <- crossprod(z, matrix_scores)
  draws <- list()
  sizes <- integer()
  left <- B
  while (left > 0) {
    width <- min(left, batch)
    x <- sample_rank_sums(matrix_scores, z, width, block, "cpp_smaller")
    draws[[length(draws) + 1L]] <- x
    sizes <- c(sizes, nrow(x))
    left <- left - width
  }
  rows <- do.call(rbind, c(list(observed), draws))
  offset <- 0L
  sums <- lapply(pieces, function(p) {
    columns <- offset + seq_len(ncol(p$pieces))
    offset <<- max(columns)
    riposte:::riposte_exact_assemble(rows[, columns, drop = FALSE], p$den)
  })
  names(sums) <- names(scores)
  list(sums = sums, max_batch = max(sizes), pieces = pieces)
}

compare_test <- function(y, z, block, B, method, decimals = NULL, rule = "midp",
                         batch = floor(1e7 / length(z)), audit = FALSE) {
  stopifnot(method %in% c("labels", "sums"), batch >= 1, B > 0)
  now <- function() { as.numeric(Sys.time()) }
  start <- now()
  data <- riposte:::riposte_exact_outcomes(y, decimals)
  scores <- riposte:::riposte_exact_scores(data$value, data$stored, block)
  scored <- now()
  covariance <- riposte:::riposte_exact_cov(scores, block, z)
  ready <- now()
  include <- if (audit) { c(scores, audit_scores(length(z))) } else { scores }
  result <- switch(method, labels = labels, sums = direct)(include, z, block, B, batch)
  sums <- result$sums[names(scores)]
  summed <- now()
  q <- riposte:::riposte_exact_q(sums, covariance)
  evaluated <- now()
  P <- riposte:::riposte_exact_sum_p(sums, "two.sided", rule)
  P <- cbind(P, quadratic = riposte:::riposte_exact_p(q$num, rule))
  combined <- riposte:::riposte_minp_smallest(log(P), rule, TRUE, length(q$kept))
  end <- now()
  timing <- diff(c(start, scored, ready, summed, evaluated, end))
  names(timing) <- c("score", "covariance", "sum_time", "quadratic", "combine")
  codes <- if (audit) {
    do.call(cbind, lapply(result$sums[-seq_along(scores)], function(x) {
      as.numeric(x$num)
    }))
  }
  list(sums = sums, q = q, components = P, p.value = combined$p.value,
       audit = codes, pieces = result$pieces, max_batch = result$max_batch,
       times = timing, elapsed = end - start)
}
