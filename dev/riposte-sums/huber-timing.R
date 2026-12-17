# Build inputs in a separate process so the pairwise distance calculations
# in riposte's test helper cannot determine the peak memory of either method.
args <- commandArgs(trailingOnly = TRUE)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")
source("dev/riposte-sums/huber-blocks.R")
RNGkind("Mersenne-Twister", sample.kind = "Rejection")
n <- as.integer(args[2])
kind <- args[3]
stopifnot(n >= 50L, n %% 50 == 0, kind %in% c("digits15", "places2"))
file <- file.path(Sys.getenv("HUBER_WORK"), paste0("h-", kind, "-", n, ".rds"))
if (args[1] == "inputs") {
  set.seed(63)
  y <- rnorm(n)
  h <- lapply(seq_len(n / 50), function(b) {
    v <- y[(b - 1) * 50 + seq_len(50)]
    outcomes <- if (kind == "digits15") {
      exact_read15(v)
    } else {
      exact_decimals(round(v, 2), 2)
    }
    x <- exact_block_scores(outcomes)$huber
    x - sum(x) / 50
  })
  saveRDS(do.call(c, h), file, compress = FALSE)
  quit("no")
}

engine <- args[1]
B <- as.integer(args[4])
seed <- as.integer(args[5])
directory <- args[6]
# Register bigq's length and subset methods before inspecting the RDS.
loadNamespace("gmp") |> invisible()
h <- readRDS(file)
stopifnot(length(h) == n, engine %in% c("global", "block"))
z <- rep(rep(1:0, each = 25), n / 50)
block <- rep(seq_len(n / 50), each = 50)
batch <- 128L

trial <- function(h, z, block, B) {
  set.seed(seed)
  start <- Sys.time()
  plan <- prepare_huber_blocks(h, z, block, shared = engine == "global")
  den <- plan$common
  ready <- Sys.time()
  totals <- huber_totals(plan, B, batch)
  scored <- Sys.time()
  p <- integer_shares(list(huber = totals), "two.sided", "midp")
  end <- Sys.time()
  stopifnot(length(totals) == B + 1L, nrow(p) == B + 1L)
  elapsed <- function(a, b) { as.numeric(difftime(a, b, units = "secs")) }
  summary <- data.frame(n = length(z), kind, B, seed, engine, p = p[1, 1],
                        entries = length(plan$parts),
                        score_mib = length(plan$parts) * 8 / 2^20,
                        prepare = elapsed(ready, start), sample_sum = elapsed(scored, ready),
                        order_p = elapsed(end, scored), total = elapsed(end, start))
  list(summary = summary, check = list(den, totals, p, .Random.seed))
}

# Both workers warm up on the same first two blocks. Check equality
# using all signed numerators with their denominator, outside the timer.
warm <- seq_len(min(n, 100L))
invisible(trial(h[warm], z[warm], block[warm], 8L))
invisible(gc())
result <- trial(h, z, block, B)
write.csv(result$summary, file.path(directory, "times.csv"), row.names = FALSE)
saveRDS(result$check, file.path(directory, "check.rds"), compress = FALSE)
