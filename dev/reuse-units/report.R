# Run in dev/reuse-units. Each input includes one record per fresh
# process. The labels are replayed in groups of 100 on both machines.
results <- lapply(c("laptop", "koelsch"), function(machine) {
  x <- read.csv(paste0(machine, ".csv"))
  stopifnot(nrow(x) == 288L, identical(sort(x$session), 1:288))
  x$machine <- machine
  x
})
x <- do.call(rbind, results)
key <- c("design", "B", "seed")
# Compare every seed across both tasks, machines and builds. Ignore
# machine-dependent process peaks and elapsed times for this check.
stream <- c(key, "label_hash", "rng", "replay_rng", "draws", "verified")
test <- c(stream, "hits", "ties", "p")
stopifnot(nrow(unique(x[stream])) == 72L,
          nrow(unique(subset(x, task == "test")[test])) == 72L,
          all(x$rng == x$replay_rng), all(x$verified == x$B))
print(aggregate(verified ~ task + build + machine, x, sum))

# Seven designs and three seeds also have an earlier independent
# baseline. Compare each matching record, without using its time.
prior <- subset(read.csv("../sparse-sampling/laptop.csv"), build == "baseline")
common <- c(test, "task", "build")
stopifnot(nrow(prior) == 84L,
          nrow(merge(prior[common], results[[1]][common], by = common)) == 84L)

by_seed <- c("machine", "design", "task", "B", "seed")
wide <- reshape(x[c(by_seed, "build", "elapsed", "peak_mib", "session")],
                idvar = by_seed, timevar = "build", direction = "wide")
stopifnot(!anyNA(wide), nrow(wide) == 2L * 144L, all(table(wide$machine) == 144L))
paired <- transform(wide, reuse_first = session.reuse < session.baseline,
                    ms_saved = 1000 * (elapsed.baseline - elapsed.reuse))
write.csv(paired, "paired.csv", row.names = FALSE)

# Show the ratio of median times alongside the range of paired
# savings. A sign change in the range means the winner varied.
group <- by_seed[1:4]
summaries <- lapply(split(paired, paired[group], drop = TRUE), function(g) {
  stopifnot(nrow(g) == 4L, sum(g$reuse_first) == 2L)
  baseline_ms <- median(g$elapsed.baseline) * 1000
  reuse_ms <- median(g$elapsed.reuse) * 1000
  data.frame(g[1, group], baseline_ms, reuse_ms,
             ratio = baseline_ms / reuse_ms, faster = sum(g$ms_saved > 0),
             min_saved = min(g$ms_saved), max_saved = max(g$ms_saved),
             baseline_mib = median(g$peak_mib.baseline),
             reuse_mib = median(g$peak_mib.reuse))
})
out <- do.call(rbind, summaries)
out <- out[order(out$task, out$B, out$design, out$machine), ]
write.csv(out, "summary.csv", row.names = FALSE)
print(subset(out, B == 10000), digits = 4, row.names = FALSE)
