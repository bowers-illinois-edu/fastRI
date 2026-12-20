# Run twice from fresh R sessions with the same callers and RNG settings.
# Pass the mode, the path to the reference and the expected fastRI library.
library(fastRI)
library(testthat)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, args[1] %in% c("record", "compare"))
record <- args[1] == "record"
path <- args[2]
stopifnot(file.exists(path) == !record)
stopifnot(identical(normalizePath(find.package("fastRI")),
                    normalizePath(file.path(args[3], "fastRI"), mustWork = TRUE)),
          requireNamespace("highs"), packageVersion("RIQITE") >= "1.0.2",
          packageVersion("CMRSS") >= "0.3.1.9001",
          packageVersion("riposte") >= "0.0.0.9018")
for (pkg in c("fastRI", "CMRSS", "riposte", "RIQITE")) {
  print(c(pkg, as.character(packageVersion(pkg)), find.package(pkg)))
}

# The unadjusted Cauchy test calls fastRI for each component. With one
# component its combined p-value must equal that component's p-value.
# In four pairs with scores -1 and 1 we observe three high scores.
# Use the analytic saddlepoint from test-pvalue-units.R, not the exact
# discrete tail. Neither package should sample assignments for this test.
z <- c(rep(0:1, 3), 1, 0)
b <- rep(1:4, each = 2)
h <- atanh(1/2)
w <- sqrt(2 * (2 * h - 4 * log(cosh(h))))
u <- h * sqrt(4 * (1 - tanh(h)^2))
upper <- stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1/u - 1/w)
set.seed(441)
before <- .Random.seed
components <- numeric()
for (unit in c(1, 1e154, 1e-200)) {
  d <- data.frame(y = rep(c(-1, 1), 4) * unit, z = z, b = b)
  for (side in c("greater", "two.sided")) {
    fit <- riposte::riposte_test(y ~ z | b, d, representations = list(raw = identity),
                                 statistic = "cauchy", engine = "saddlepoint",
                                 alternative = side)
    wanted <- if (side == "greater") { upper } else { 2 * upper }
    expect_equal(fit$component_p, c(raw = wanted), tolerance = 1e-6)
    expect_equal(fit$p.value, wanted, tolerance = 1e-6)
    components <- c(components, fit$component_p, fit$p.value)
  }
}
expect_identical(.Random.seed, before)

# Use CMRSS's mixed-block study from its test-fastRI-blocks.R and the
# same people under complete randomization. Compare the ordered draws
# as well as p-values because a changed sequence can give the same tail.
b <- factor(c("p", "q", "b", "a", "p", "q", "b", "a", "b", "a", "a"),
            levels = c("a", "b", "q", "p"))
z <- as.integer(1:11 %in% c(5, 6, 9, 10, 11))
y <- c(1, 8, 2, 3, 9, 4, 5, 6, 10, 7, 11)
B <- 10000L
set.seed(821)
complete <- CMRSS::assign_CRE(length(z), sum(z), B)
complete_state <- .Random.seed
expect_identical(dim(complete), c(length(z), B))
expect_true(all(colSums(complete) == sum(z)))
set.seed(821)
cre <- CMRSS::comb_p_val_cre(z, y, length(z), 0, list(list(name = "Wilcoxon")),
                             nperm = B)
expect_identical(.Random.seed, complete_state)
# For complete randomization CMRSS assigns treatment to rank positions.
# In the observed study treatment labels refer to people in input order.
null <- drop(crossprod(seq_along(y), complete))
observed <- sum(rank(y) * z)
expect_equal(cre, mean(null >= observed), tolerance = 1e-14)

set.seed(822)
blocked <- CMRSS::assign_block(CMRSS::summary_block(z, b), B)
blocked_state <- .Random.seed
expect_identical(dim(blocked), c(length(z), B))
for (rows in split(seq_along(b), b)) {
  expect_true(all(colSums(blocked[rows, , drop = FALSE]) == sum(z[rows])))
}
methods <- CMRSS:::polynomial_methods(c(2, 3), c(4, 3, 2, 2))
set.seed(822)
sre <- CMRSS::pval_comb_block(z, y, sum(z), 0, b, methods, null.max = B,
                              opt.method = "ILP_highs", statistic = FALSE)
expect_identical(.Random.seed, blocked_state)
expect_true(all(c(cre, sre) > 0 & c(cre, sre) < 1))

result <- list(complete = complete, blocked = blocked, cre = cre, sre = sre,
               complete_state = complete_state, blocked_state = blocked_state,
               riposte = components)
print(c(complete = cre, blocked = sre))
if (record) {
  saveRDS(result, path)
} else {
  reference <- readRDS(path)
  expect_identical(names(result), names(reference))
  for (key in names(result)) {
    expect_identical(result[[key]], reference[[key]], info = key)
  }
}
