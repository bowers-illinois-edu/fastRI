# Read results from fresh processes. Verify coverage before comparing
# runs so a missing or repeated seed cannot change a median unnoticed.
read_joint <- function(machine) {
  file <- file.path("dev/riposte-sums", paste0("joint-", machine, ".csv"))
  x <- read.csv(file)
  stopifnot(nrow(x) == 48L, setequal(x$B, c(1000, 10000)),
            setequal(x$n, c(500, 5000)), setequal(x$seed, 901:903),
            setequal(x$engine, c("joint", "replay")),
            setequal(x$kind, c("places2", "digits15")),
            all(with(x, table(n, kind, B, seed, engine)) == 1L),
            all(nchar(x$sha256) == 64L), all(x$p > 0 & x$p <= 1),
            all(x$peak_mib > 0), all(x$draw_sum > 0),
            all(abs(with(x, total - scores - prepare - draw_sum -
                           quadratic - pvalues)) < 1e-8))
  x$machine <- machine
  x
}

all_runs <- rbind(read_joint("laptop"), read_joint("koelsch"))
settings <- with(all_runs, interaction(n, kind, B, seed))
stopifnot(all(vapply(split(all_runs, settings), function(d) {
  # R's CSV output can differ in the last printed digit on the two
  # systems. Check the binary result exactly, including every p-value.
  nrow(d) == 4L && length(unique(d$sha256)) == 1L &&
    length(unique(round(d$p * (d$B + 1)))) == 1L
}, logical(1))))

# Use the same seed and input to compare each pair. A ratio of
# separate medians need not equal the median of paired ratios.
keys <- c("machine", "n", "kind", "B", "seed")
pairs <- merge(subset(all_runs, engine == "joint"), subset(all_runs, engine == "replay"),
               by = keys, suffixes = c(".joint", ".replay"))
pairs$joint_faster <- as.integer(pairs$total.joint < pairs$total.replay)
pairs$draw_faster <- as.integer(pairs$draw_sum.joint < pairs$draw_sum.replay)
pairs$draw_saved <- pairs$draw_sum.replay - pairs$draw_sum.joint
pairs$time_saved <- pairs$total.replay - pairs$total.joint
pairs$quadratic_share <- 100 * pairs$quadratic.joint / pairs$total.joint
medians <- aggregate(cbind(total.replay, total.joint, draw_sum.replay, draw_sum.joint,
                           peak_mib.replay, peak_mib.joint, quadratic.joint, quadratic_share,
                           time_saved, draw_saved) ~ machine + n + kind + B, pairs, median)
wins <- aggregate(cbind(joint_faster, draw_faster) ~ machine + n + kind + B, pairs, sum)
report <- merge(medians, wins)
options(width = 220)
print(report[with(report, order(n, kind, B, machine)), ], digits = 5, row.names = FALSE)
print(colSums(wins[c("joint_faster", "draw_faster")]))
