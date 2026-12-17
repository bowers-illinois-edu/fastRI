# Reproduce an input-order effect in the frozen riposte draft without
# sampling. The rows of the assignment matrix follow the people.
library(fastRI)
source("dev/riposte-sums/joint.R")
block <- factor(rep(1:2, each = 5))
y <- rep(c(1, 2, 1e18, 1e18, 3e18), 2)
G <- rbind(diag(5)[, rep(1:5, 5)], diag(5)[, rep(1:5, each = 5)])
observed <- which(G[1, ] == 1 & G[7, ] == 1)

# In each block the median is M. The five absolute deviations in
# increasing order are 0, 0, M - 2, M - 1, 2M. Only the last score
# needs clipping. Check which row orders give those exact scores.
M <- gmp::as.bigq(1e18)
scale <- (M - 2) * gmp::as.bigq(14826, 10000)
correct <- (gmp::as.bigq(y[1:5]) - M) / scale
correct[5] <- gmp::as.bigq(1345, 1000)
centered <- (correct - sum(correct) / 5)[rep(1:5, 2)]

probe <- function(ix) {
  v <- draft$riposte_exact_outcomes(y[ix])$value
  scores <- draft$riposte_exact_scores(v, y[ix], block)
  p <- draft$riposte_exact_pvalues(y[ix], block, G[ix, ])
  q <- draft$riposte_exact_quadratic(y[ix], block, G[ix, ])
  minimum <- apply(cbind(p, q$midp), 1, min)
  data.frame(correct_huber = all(scores$huber == centered[ix]),
             huber_midp = p[observed, "huber"],
             combined = mean(minimum <= minimum[observed]))
}
print(rbind(original = probe(1:10),
            swap_first_block = probe(c(2, 1, 3:10)),
            swap_both_blocks = probe(c(2, 1, 3:5, 7, 6, 8:10))))

# Check for the same ordering problem in every benchmark block.
# Count ties after conversion to double between distinct exact
# deviations. Equal exact deviations cannot affect the median.
raw <- readRDS(file.path(Sys.getenv("HUBER_WORK"), "outcomes.rds"))
for (places in list(NULL, 2L)) {
  data <- if (is.null(places)) { raw } else { round(raw, places) }
  for (v in split(data, rep(1:100, each = 50))) {
    x <- draft$riposte_exact_outcomes(v, places)$value
    d <- abs(x - draft$riposte_exact_median(x))
    stopifnot(length(unique(as.numeric(d))) == length(unique(as.character(d))))
  }
}

# Also compare the complete prototype with the unmodified draft's
# matrix calculations on the first 500 units of both benchmark inputs.
block <- factor(rep(1:10, each = 50))
z <- rep(rep(1:0, each = 25), 10)
y <- raw[1:500]
for (places in list(NULL, 2L)) {
  v <- if (is.null(places)) { y } else { round(y, places) }
  set.seed(901)
  G <- cbind(z, blocked_randomization_batches(z, block, 1000, sampler = "cpp")())
  p <- draft$riposte_exact_pvalues(v, block, G, decimals = places)
  q <- draft$riposte_exact_quadratic(v, block, G, decimals = places)
  set.seed(901)
  r <- joint_minp(v, z, block, 1000, decimals = places)
  expected <- cbind(p, quadratic = q$midp)
  m <- apply(expected, 1, min)
  stopifnot(identical(q$kept, r$kept), identical(expected, r$components),
            identical(mean(m <= m[1]), r$p.value))
  print(r$p.value)
}
