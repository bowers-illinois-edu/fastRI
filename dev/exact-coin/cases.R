# Identical, deterministic inputs for both packages. Scores are positive
# whole numbers. The treated count in each stratum is fixed by z.
rank_case <- function(selected) {
  list(score = 1:64, z = as.integer(1:64 %in% selected), block = NULL)
}

# One of two, one of four and two of three. Repeat the same design
# independently twelve times. Observed sums are 2 + 4 + 4 per copy.
mixed <- list(score = rep(c(1, 2, 1, 2, 2, 4, 1, 3, 4), 12),
              z = rep(c(0, 1, 0, 0, 0, 1, 1, 1, 0), 12),
              block = rep(1:36, rep(c(2, 4, 3), 12)))

cases <- list(
  ranks_center = rank_case(17:48),
  ranks_cutoff = rank_case(21:52),
  ranks_rare = rank_case(c(32, 34:64)),
  binary = list(score = rep(1:2, each = 80),
                z = rep(c(1, 0, 1, 0), c(34, 46, 46, 34)), block = NULL),
  pairs = list(score = rep(2:1, 80),
               z = c(rep(1:0, 48), rep(0:1, 32)),
               block = rep(1:80, each = 2)),
  varying_pairs = list(score = as.vector(rbind(1 + rep(1:4, 20), 1)),
                       z = c(rep(1:0, 48), rep(0:1, 32)),
                       block = rep(1:80, each = 2)),
  mixed = mixed
)
