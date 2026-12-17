# Run from fastRI's root. Compare methods on the same exact inputs,
# assignments, and p-value rule. Use one BLAS thread for crossprod().
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")

matrix_parts <- function(parts, z, block, B) {
  draw <- blocked_randomization_batches(z, block, B, sampler = "cpp")
  result <- matrix(0, B, ncol(parts))
  done <- 0L
  while (done < B) {
    batch <- crossprod(draw(), parts)
    result[done + seq_len(nrow(batch)), ] <- batch
    done <- done + nrow(batch)
  }
  result
}

trial <- function(engine, scores, z, block, B, seed) {
  invisible(gc())
  set.seed(seed)
  start <- Sys.time()
  plan <- prepare_parts(scores, z)
  observed <- crossprod(z, plan$parts)
  drawing <- Sys.time()
  if (engine == "direct") {
    simulated <- fastRI:::sample_rank_sums(plan$parts, z, B, strata = block)
  } else {
    simulated <- matrix_parts(plan$parts, z, block, B)
  }
  finishing <- Sys.time()
  parts <- rbind(observed, simulated)
  totals <- restore_numerators(plan, parts)
  p <- integer_shares(totals, "two.sided", "midp")
  minimum <- apply(p, 1, min)
  combined <- mean(minimum <= minimum[1])
  end <- Sys.time()
  elapsed <- function(t1, t0) { as.numeric(difftime(t1, t0, units = "secs")) }
  row <- data.frame(engine, B, seed, columns = ncol(plan$parts),
                    huber = unname(plan$widths["huber"]), p = combined,
                    encode = elapsed(drawing, start),
                    draw_sum = elapsed(finishing, drawing),
                    finish = elapsed(end, finishing), total = elapsed(end, start))
  # Comparison outside the timed calculation includes all observed and
  # simulated signed sums. Each pair must also leave the same next draw.
  sums <- restore_sums(plan, parts)
  stopifnot(identical(p, exact_shares(sums, "two.sided", "midp")))
  list(row = row, check = list(.Random.seed, lapply(sums, as.character), p, combined))
}

RNGkind("Mersenne-Twister", sample.kind = "Rejection")
set.seed(63)
y <- rnorm(500)
block <- rep(1:10, each = 50)
z <- rep(rep(1:0, each = 25), 10)
first <- TRUE
for (kind in c("places2", "digits15")) {
  outcomes <- if (kind == "places2") { exact_decimals(round(y, 2), 2) } else { exact_read15(y) }
  # Score construction is riposte's job. Its test helper uses pairwise
  # distances for clarity, so we exclude it from both timings.
  scores <- exact_scores_all(outcomes, block)
  for (engine in c("direct", "matrix")) {
    invisible(trial(engine, scores, z, block, 10L, 901L))
  }
  for (B in c(1000L, 10000L)) {
    for (seed in 901:903) {
      order <- c("direct", "matrix")
      if ((seed + B / 1000) %% 2 == 1) {
        order <- rev(order)
      }
      a <- trial(order[1], scores, z, block, B, seed)
      b <- trial(order[2], scores, z, block, B, seed)
      stopifnot(identical(a$check, b$check))
      rows <- data.frame(outcomes = kind, rbind(a$row, b$row))
      write.table(rows, file = stdout(), sep = ",", row.names = FALSE,
                  col.names = first, quote = FALSE)
      first <- FALSE
      flush(stdout())
    }
  }
}
