# Hold the assignments fixed to distinguish a change of tie rule from
# Monte Carlo variation. Compare with an isolated copy of riposte.
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")
stopifnot(packageVersion("riposte") == "0.0.0.9017")

minimum_p <- function(p) {
  smallest <- apply(p, 1, min)
  mean(smallest <= smallest[1])
}

# Treat two of four. Enumerate all pairs here to get exact fractions.
# The sampled version of this example is in test-direct.R.
gift <- c(1e9, 0.01, 0.02, 0)
block <- rep(1, 4)
G <- combn(1:4, 2, function(ix) { as.numeric(1:4 %in% ix) })
G <- G[, c(2, 1, 3:6)]
gift_scores <- exact_scores_all(exact_decimals(gift, 2), block)
parts <- prepare_parts(gift_scores, G[, 1])
gift_sums <- restore_sums(parts, crossprod(G, parts$parts))
raw <- riposte::riposte_score_matrix(gift, block)$scores[, "raw"]
old <- drop(crossprod(G, raw))
cat("alternative,rule,exact,legacy\n")
for (alt in c("greater", "two.sided")) {
  for (rule in c("randomization", "midp")) {
    p <- exact_shares(gift_sums, alt, rule)[, "raw"]
    ref <- exact_pvalues(exact_sums(gift_scores$raw, G), alt, rule)
    legacy <- if (rule == "midp") {
      riposte::riposte_midp(old, alt)
    } else {
      riposte:::riposte_randp(old, alt)
    }
    stopifnot(identical(p, ref))
    cat(sprintf("%s,%s,%.17g,%.17g\n", alt, rule, p[1], legacy[1]))
  }
}

# The six-component minimum-p test here deliberately excludes the
# optional quadratic statistic. Use riposte's own centering and tie
# comparisons for the legacy calculation.
block <- rep(1:2, c(4, 6))
z <- c(1, 0, 0, 0, 0, 1, 1, 0, 0, 0)
y <- c(3, 4, 5, 40, 3, 7, 18, 9, 12, 22)
set.seed(51)
G <- cbind(z, blocked_randomization_batches(z, block, 1000, sampler = "cpp")(),
           deparse.level = 0)
cat("divisor,rule,fractions,digits15,legacy,rows_changed_digits15,rows_changed_legacy\n")
for (divisor in c(1, 100, 2^30)) {
  scores <- exact_scores_all(gmp::as.bigq(y, divisor), block)
  set.seed(51)
  sums <- direct_exact_sums(scores, z, block, 1000)
  # Rescaling exactly and then reading 15 significant digits need not
  # preserve all the same ties. Check both interpretations on the same G.
  printed <- exact_scores_all(exact_read15(y / divisor), block)
  set.seed(51)
  other <- direct_exact_sums(printed, z, block, 1000)
  for (name in names(printed)) {
    stopifnot(all(other[[name]] == exact_sums(printed[[name]], G)))
  }
  old_scores <- riposte::riposte_score_matrix(y / divisor, block)$scores
  stopifnot(identical(colnames(old_scores), names(sums)))
  mu <- riposte::riposte_sw_moments(old_scores, z, block)$mu
  old_sums <- sweep(crossprod(G, old_scores), 2, mu)
  for (rule in c("midp", "randomization")) {
    p <- exact_shares(sums, "two.sided", rule)
    p15 <- exact_shares(other, "two.sided", rule)
    fun <- if (rule == "midp") { riposte::riposte_midp } else { riposte:::riposte_randp }
    old_p <- apply(old_sums, 2, fun)
    legacy <- riposte:::riposte_minp(old_scores, z, block, draws = G,
                                     pvalue = rule, quadratic = FALSE)
    stopifnot(legacy$p.value == minimum_p(old_p))
    cat(sprintf("%.0f,%s,%.17g,%.17g,%.17g,%d,%d\n", divisor, rule, minimum_p(p),
                minimum_p(p15), legacy$p.value, sum(rowSums(p != p15) > 0),
                sum(rowSums(p != old_p) > 0)))
  }
}
