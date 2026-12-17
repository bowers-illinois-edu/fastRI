# Extra compatibility check against a frozen copy of riposte's own
# development code. Keep it out of the installed package namespace.
library(fastRI)
source("dev/riposte-sums/direct.R")
draft <- new.env(parent = asNamespace("riposte"))
for (name in c("exact-outcomes.R", "exact-scores.R", "exact-sums.R")) {
  sys.source(file.path(Sys.getenv("RIPOSTE_EXACT_SOURCE"), name), envir = draft)
}

compare_components <- function(y, decimals) {
  block <- factor(rep(1:2, 6))
  z <- rep(c(1, 0, 0, 1), 3)
  scores <- draft$riposte_exact_scores(
    draft$riposte_exact_outcomes(y, decimals)$value, y, block
  )
  set.seed(901)
  G <- cbind(z, blocked_randomization_batches(z, block, 1000, sampler = "cpp")(),
             deparse.level = 0)
  set.seed(901)
  sums <- direct_exact_sums(scores, z, block, 1000)
  for (name in names(scores)) {
    other <- draft$riposte_exact_sums(scores[[name]], G)
    stopifnot(length(sums[[name]]) == ncol(G),
              all(sums[[name]] == gmp::as.bigq(other$num, other$den)))
  }
  for (rule in c("midp", "randomization")) {
    for (alternative in c("greater", "less", "two.sided")) {
      p <- draft$riposte_exact_pvalues(y, block, G, alternative = alternative,
                                       rule = rule, decimals = decimals)
      stopifnot(identical(p, exact_shares(sums, alternative, rule)))
    }
  }
  message("Matched six sums and all six comparisons on ", ncol(G), " assignments.")
}

set.seed(37)
compare_components(rnorm(12), NULL)
compare_components(c(0, -7, 0, -4, 0, 1, 0, 1, 3, 6, 9, 21) / 10, 1L)

# Enumerate the 4 * 15 assignments from compare.R. By treating each
# assignment in turn as observed we can see whether a change in ties
# ever changes the combined result on this design.
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
block <- factor(rep(1:2, c(4, 6)))
y <- c(3, 4, 5, 40, 3, 7, 18, 9, 12, 22)
pairs <- combn(5:10, 2)
G <- vapply(seq_len(60), function(i) {
  treated <- c(1 + (i - 1) %% 4, pairs[, ceiling(i / 4)])
  as.numeric(1:10 %in% treated)
}, numeric(10))
stopifnot(ncol(unique(G, MARGIN = 2)) == 60)
set.seed(51)
draw <- blocked_randomization_batches(G[, 1], block, 1000, sampler = "cpp")
sampled <- cbind(G[, 1], draw(), deparse.level = 0)
code <- function(z) { drop(crossprod(2^(0:9), z)) }
index <- match(code(G), code(sampled))
stopifnot(!anyNA(index))
components <- function(yq) {
  scores <- exact_scores_all(yq, block)
  set.seed(51)
  sums <- direct_exact_sums(scores, G[, 1], block, 1000)
  ordered <- lapply(sums, function(x) { x[index] })
  reference <- vapply(scores, function(x) {
    exact_pvalues(exact_sums(x, G))
  }, numeric(ncol(G)))
  p <- exact_shares(ordered, "two.sided", "midp")
  stopifnot(identical(p, reference))
  p
}
combine <- function(p) {
  minima <- apply(p, 1, min)
  rank(minima, ties.method = "max") / length(minima)
}
original <- components(gmp::as.bigq(y))
scaled <- components(gmp::as.bigq(y, 2^30))
printed <- components(exact_read15(y / 2^30))
stopifnot(identical(original, scaled),
          identical(printed, draft$riposte_exact_pvalues(y / 2^30, block, G)))
result <- data.frame(treated = apply(G, 2, function(x) { paste(which(x == 1), collapse = "-") }),
                     exact = combine(scaled), digits15 = combine(printed))
write.csv(result, stdout(), row.names = FALSE)

# Trace one changed result to the maximum-distance score. This is the
# largest distance to another outcome within a block, centered by block.
observed <- match("1-8-9", result$treated)
for (outcomes in list(gmp::as.bigq(y, 2^30), exact_read15(y / 2^30))) {
  s <- exact_scores_all(outcomes, block)$max_dist
  a <- abs(exact_sums(s, G))
  ties <- as.logical(a == a[observed])
  message("Maximum distance: ", sum(as.logical(a > a[observed])),
          " more extreme. Tied triples: ", paste(result$treated[ties], collapse = ", "))
}
