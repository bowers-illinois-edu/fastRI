# Rscript --vanilla report.R in dev/sparse-sampling after both runs.
laptop <- read.csv("laptop.csv")
koelsch <- read.csv("koelsch.csv")
keys <- c("design", "B", "task", "seed", "build")
identifiers <- c(keys, "draws", "verified", "rng", "replay_rng", "label_hash",
                 "hits", "ties", "p")
stopifnot(nrow(laptop) == 252L,
          identical(laptop[identifiers], koelsch[identifiers]))
d <- rbind(data.frame(machine = "laptop", laptop),
           data.frame(machine = "koelsch", koelsch))

# Within one design each row represents the mean per call for one seed.
# Keep the within-seed time comparisons as well as the three medians.
groups <- c("machine", "design", "B", "task")
wide <- reshape(d[c(groups, "seed", "build", "elapsed", "peak_mib")],
                idvar = c(groups, "seed"), timevar = "build", direction = "wide")
stopifnot(!anyNA(wide))
wide$numbered_faster <- wide$elapsed.numbered < wide$elapsed.baseline
wide$batched_faster <- wide$elapsed.batched < wide$elapsed.baseline
medians <- aggregate(wide[grep("^(elapsed|peak_mib)", names(wide))],
                     wide[groups], median)
wins <- aggregate(wide[c("numbered_faster", "batched_faster")], wide[groups], sum)
out <- merge(medians, wins, by = groups)
out$numbered_ratio <- out$elapsed.baseline / out$elapsed.numbered
out$batched_ratio <- out$elapsed.baseline / out$elapsed.batched
write.csv(out, "summary.csv", row.names = FALSE)
print(aggregate(verified ~ machine + task, d, sum))

for (what in c("test", "labels")) {
  rows <- subset(out, B == 10000 & task == what)
  ms <- round(1000 * rows[grep("^elapsed", names(rows))], 3)
  mib <- round(rows[grep("^peak_mib", names(rows))], 1)
  print(cbind(rows[c("machine", "design")], ms, mib,
              rows[c("numbered_faster", "batched_faster")]), row.names = FALSE)
}

# Predict calls to unif_rand(), excluding fixed strata and pairs.
# R draws 16-bit pieces until it has more bits than it needs.
direct <- function(s) {
  bits <- ceiling(log2(s))
  (bits %/% 16 + 1) * 2^bits / s
}
# A group of ordered choices consumes two pieces per attempt.
# Only the largest multiple of the group size is usable.
group <- function(s) {
  stopifnot(s <= 2^30)
  2 * 2^30 / (floor(2^30 / s) * s)
}
print(rbind(
  ten_of_100 = c(direct = sum(direct(100:91)), numbered = direct(17310309456440),
                 batched = sum(group(c(prod(100:98), prod(97:95), prod(94:92)))) +
                   direct(91)),
  four_of_820 = c(direct = sum(direct(820:817)), numbered = direct(choose(820, 4)),
                  batched = group(prod(820:818)) + direct(817))
))
