# Run in dev/exact-coin with R_LIBS pointing to the checked build.
# These checks are separate from timings. Each method must agree with
# the reference, including the ties, without a Monte Carlo correction.
library(coin)
library(fastRI)
source("cases.R")
options(warn = 2, digits = 17)
print(R.version.string)
print(sapply(c("fastRI", "coin", "libcoin"), function(pkg) {
  packageDescription(pkg)$Version
}))
stopifnot(packageDescription("coin")$Version == "1.4-6")
exact_tail <- getFromNamespace(".exact_linear_tail", "fastRI")

# The first factor level must correspond to the treated units. Check
# the actual sum as well as both tails. Do not rank the scores again.
check_case <- function(name, x, expected) {
  d <- data.frame(score = x$score, arm = factor(x$z, levels = 1:0))
  model <- score ~ arm
  if (!is.null(x$block)) {
    d$block <- factor(x$block)
    model <- score ~ arm | block
  }
  observed <- sum(x$score * x$z)
  stopifnot(length(expected) == 2, all(expected > 0), all(expected <= 1))
  for (i in 1:2) {
    side <- c("greater", "less")[i]
    fit <- independence_test(model, data = d, teststat = "scalar",
                             alternative = side, distribution = exact("shift"))
    fast <- exact_tail(x$score, x$z, x$block, lower.tail = i == 2)
    other <- as.numeric(pvalue(fit))
    stopifnot(as.numeric(statistic(fit, type = "linear")) == observed)
    # Use relative error even for the upper tail of 2/choose(64,32).
    # An absolute tolerance could accept zero there.
    if (any(!is.finite(c(fast, other))) ||
        any(abs(c(fast, other)/expected[i] - 1) > 1e-10)) {
      stop(sprintf("%s %s expected %.17g, fastRI %.17g, coin %.17g",
                   name, side, expected[i], fast, other))
    }
    cat(name, side, observed, expected[i], fast, other, "\n")
    if (name %in% c("pairs", "varying_pairs")) {
      # The paired shift method needs one zero in each pair. Subtracting
      # the pair minimum (one here) shifts every possible sum by 80.
      paired_data <- transform(d, score = score - 1)
      paired <- symmetry_test(model, data = paired_data, paired = TRUE,
                              teststat = "scalar", alternative = side,
                              distribution = exact("shift"))
      p <- as.numeric(pvalue(paired))
      stopifnot(as.numeric(statistic(paired, type = "linear")) == observed - 80,
                abs(p/expected[i] - 1) < 1e-10)
      cat(paste0(name, "_special"), side, observed - 80, expected[i], fast, p, "\n")
    }
  }
}

# Every legal assignment in each small design serves as the observation.
# The labels below come from the design, independently of either package.
check_all <- function(name, score, labels, block = NULL) {
  totals <- drop(crossprod(labels, score))
  for (j in seq_len(ncol(labels))) {
    x <- list(score = score, z = labels[, j], block = block)
    check_case(paste0(name, j), x, c(mean(totals >= totals[j]),
                                     mean(totals <= totals[j])))
  }
}
labels <- combn(4, 2, function(i) { as.integer(1:4 %in% i) })
check_all("complete", 1:4, labels)
# Pair the 1, 2, 2, 3 stratum with scores 1, 2 in a second stratum.
z <- rbind(labels[, rep(1:6, each = 2)], rep(0:1, 6), rep(1:0, 6))
check_all("two_blocks", c(1, 2, 2, 3, 1, 2), z, c(1, 1, 1, 1, 2, 2))

# R's Wilcoxon distribution subtracts the sum of ranks 1 through m.
# Sum the masses directly to keep tiny positive upper tails.
for (name in c("ranks_center", "ranks_cutoff", "ranks_rare")) {
  x <- cases[[name]]
  u <- sum(x$score * x$z) - sum(1:32)
  values <- 0:1024
  mass <- dwilcox(values, 32, 32)
  # On the laptop sum(mass) exceeds 1 by about 3e-15. Normalize
  # both tails by the entire distribution, keeping every tie.
  stopifnot(abs(sum(mass) - 1) < 1e-12)
  expected <- c(sum(mass[values >= u]), sum(mass[values <= u])) / sum(mass)
  if (name == "ranks_rare") {
    # Only the top 32 ranks and a single exchange of 33 for 32 qualify.
    stopifnot(abs(expected[1] * choose(64, 32) - 2) < 1e-10)
  }
  check_case(name, x, expected)
}

# The number of higher scores treated is hypergeometric under complete
# randomization and binomial when each pair has exactly one higher score.
check_case("binary", cases$binary, c(phyper(45, 80, 80, 80, lower.tail = FALSE),
                                     phyper(46, 80, 80, 80)))
check_case("pairs", cases$pairs, c(pbinom(47, 80, 0.5, lower.tail = FALSE),
                                   pbinom(48, 80, 0.5)))

# Twenty pairs at each gap from 1 to 4. Twelve higher scores treated
# per gap give 12 * (1 + 2 + 3 + 4) = 120 above the minimum.
k <- as.matrix(expand.grid(rep(list(0:20), 4)))
prob <- rep(1, nrow(k))
for (j in 1:4) {
  prob <- prob * dbinom(k[, j], 20, 0.5)
}
above_min <- drop(k %*% 1:4)
check_case("varying_pairs", cases$varying_pairs,
           c(sum(prob[above_min >= 120]), sum(prob[above_min <= 120])))

# Enumerate the 24 choices in one copy. Combine twelve copies by adding
# their sums and retaining multiplicities. No pruning enters the reference.
one <- expand.grid(a = 1:2, b = c(1, 2, 2, 4), c = combn(c(1, 3, 4), 2, sum))
totals <- 0
ways <- 1
for (i in 1:12) {
  sums <- as.vector(outer(totals, rowSums(one), "+"))
  counts <- rowsum(rep(ways, nrow(one)), sums)
  totals <- as.numeric(rownames(counts))
  ways <- drop(counts)
}
stopifnot(sum(ways) == 24^12, sum(mixed$score * mixed$z) == 120)
check_case("mixed", mixed, c(sum(ways[totals >= 120]),
                            sum(ways[totals <= 120])) / sum(ways))
cat("finished\n")
