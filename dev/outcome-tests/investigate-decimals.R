# Run from the repository root. This diagnostic compares the current
# prototype with small experiments whose measurement units we know.
source("dev/outcome-tests/direct.R")
source("dev/outcome-tests/run-test.R")

# Evaluate each legal assignment as the observed one. Using a draw
# count of zero lets us exercise the same C++ summation without RNG.
all_scores <- function(Z, block, y) {
  apply(Z, 2, function(z) {
    attr(direct_batches(z, block, y, 0L), "observed")
  })
}

compare <- function(design, Z, z, block, tenths, expected) {
  # Compute the reference in whole tenths using the selected rows.
  exact <- apply(Z, 2, function(a) { sum(tenths[a == 1]) })
  converted <- whole_units(tenths / 10, digits = 1)
  cutoff <- sum(tenths[z == 1])
  stopifnot(mean(exact >= cutoff) == expected,
            all(all_scores(Z, block, converted) == exact))
  observed <- which(apply(Z, 2, function(a) { all(a == z) }))
  stopifnot(length(observed) == 1L)
  raw <- all_scores(Z, block, tenths / 10)
  # Compare every possible observed assignment, including those for
  # which rounding affects a tie away from 0.05.
  exact_p <- rank(-exact, ties.method = "max") / ncol(Z)
  raw_p <- rank(-raw, ties.method = "max") / ncol(Z)
  print(data.frame(design, legal = ncol(Z), changed = sum(raw_p != exact_p),
                   exact = exact_p[observed], decimal = raw_p[observed]))
  print(data.frame(treated = apply(Z[, exact >= cutoff, drop = FALSE], 2,
                                  function(a) { paste(which(a == 1), collapse = " ") }),
                   tenths = exact[exact >= cutoff],
                   decimal = sprintf("%.17g", raw[exact >= cutoff])))

  # Compare the complete Monte Carlo tests on identical assignments.
  # Check each decision against the enumerated values above.
  for (B in c(1000L, 10000L)) {
    set.seed(901)
    draws <- subset_batches(z, block, B, B)()
    code <- 2^(seq_along(z) - 1)
    ids <- match(drop(crossprod(code, draws)), drop(crossprod(code, Z)))
    stopifnot(!anyNA(ids))
    for (method in c("direct", "matrix")) {
      set.seed(901)
      decimal <- run_test(method, z, block, tenths / 10, B)
      set.seed(901)
      whole <- run_test(method, z, block, converted, B)
      stopifnot(identical(whole$tail, exact[ids] >= cutoff))
      if (method == "direct") {
        stopifnot(identical(decimal$tail, raw[ids] >= raw[observed]))
      }
      print(data.frame(design, B, method, decimal = decimal$p, tenths = whole$p))
    }
  }
}

# Two sums exceed 24 tenths. Two more tie at 3+6+7+8 = 4+5+7+8.
Z <- combn(8, 4, function(rows) { as.numeric(1:8 %in% rows) })
z <- as.numeric(1:8 %in% c(4, 5, 7, 8))
block <- rep(1, 8)
compare("complete", Z, z, block, 1:8, 4/70)

# Reverse the rows but keep the same observations and assignments.
compare("reversed", Z[8:1, ], rev(z), block, 8:1, 4/70)

# A real difference smaller than a commonly used tolerance. Lowering
# outcome 3 removes the tie at 24 tenths. The exact tail is now 3/70.
y <- (1:8)/10
y[3] <- y[3] - 2^-40
scores <- all_scores(Z, block, y)
obs <- attr(direct_batches(z, block, y, 0L), "observed")
print(c(exact = 3/70, strict = mean(scores >= obs),
        tolerance = mean(scores >= obs - sqrt(.Machine$double.eps)),
        rounded = mean(all_scores(Z, block, round(10*y)) >= 24)))

# In three pairs we can select the same three numbers in opposite
# orders. Two assignments exceed six tenths and four tie.
first <- t(as.matrix(expand.grid(rep(list(c(0, 1)), 3))))
pairs <- unname(rbind(first, 1 - first))
compare("pairs", pairs, rep(c(1, 0), each = 3), rep(1:3, 2),
        c(1, 2, 3, 3, 2, 1), 6/8)
