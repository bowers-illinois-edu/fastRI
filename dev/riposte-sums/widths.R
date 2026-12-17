# Project the space for the Huber score columns without allocating them.
# Computing exact scores separately inside each block avoids an n by n
# matrix. Keep just a denominator and the largest magnitude per block.
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")

profile_width <- function(outcomes, kind) {
  blocks <- length(outcomes) / 50
  d <- gmp::as.bigz(1)
  largest <- gmp::as.bigq(0)
  for (b in seq_len(blocks)) {
    ix <- (b - 1) * 50 + seq_len(50)
    huber <- exact_block_scores(outcomes[ix])$huber
    centered <- huber - sum(huber) / 50
    d <- gmp::lcm.bigz(d, common_denominator(gmp::denominator(centered)))
    largest <- max(largest, max(abs(centered)))
    if (b %in% c(1, 10, 100, 500, 1000, 2000)) {
      # The largest absolute scaled numerator determines the width of
      # this representation. Every block has 25 treated units.
      bits <- 53 - ceiling(log2(25 * b))
      width <- ceiling(gmp::sizeinbase(integer_scores(largest, d), 2) / bits)
      if (b <= 10) {
        # Check the projection against the actual matrix at small n.
        y <- outcomes[seq_len(50 * b)]
        scores <- exact_scores_all(y, rep(seq_len(b), each = 50))
        plan <- prepare_parts(scores, rep(1:0, 25 * b))
        stopifnot(plan$widths["huber"] == width)
      }
      cat(sprintf("%s,%d,%d,%d,%d,%.6f\n", kind, 50 * b, bits,
                  gmp::sizeinbase(d, 2), width, 8 * 50 * b * width / 2^20))
      flush(stdout())
    }
  }
}

set.seed(63)
y <- rnorm(100000)
cat("outcomes,n,bits_per_column,denominator_bits,columns,score_mib\n")
profile_width(exact_read15(y), "digits15")
profile_width(exact_decimals(round(y, 2), 2), "places2")
