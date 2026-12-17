# After the timing checks, compare the ordered test statistics and final
# RNG states across machines. CSV output may round the last digit of p.
read_runs <- function(file) {
  d <- read.csv(file)
  expected <- (d$hits + 1) / (d$B + 1)
  stopifnot(nrow(d) == 198, !anyDuplicated(d[c("id", "seed", "build")]),
            all(abs(d$p - expected) <= 1e-15))
  d$p <- expected
  d[order(d$build, d$id, d$seed), ]
}

a <- read_runs("laptop.csv")
b <- read_runs("koelsch.csv")
for (key in setdiff(names(a), c("elapsed", "cpu"))) {
  stopifnot(identical(a[[key]], b[[key]]))
}

# Classify the cases from the known design sizes, independently of C++.
compare <- function(d) {
  groups <- split(d, d$id)
  out <- lapply(groups, function(x) {
    current <- subset(x, build == "baseline")
    previous <- subset(x, build == "candidate")
    changed <- subset(x, build == "switch")
    stopifnot(identical(current$seed, 901:903), identical(previous$seed, 901:903),
              identical(changed$seed, 901:903))
    n <- x$units[1]
    choice <- if (x$id[1] == "mixed") {
      "mixed"
    } else if (x$id[1] == "2049-25") {
      "direct"
    } else if (n %in% c(2049, 2304, 3072, 3640, 10922)) {
      "15-bit"
    } else {
      "R"
    }
    data.frame(id = x$id[1], n, treated = x$treated[1], choice,
               current = median(current$elapsed), previous = median(previous$elapsed),
               switched = median(changed$elapsed), current_cpu = median(current$cpu),
               previous_cpu = median(previous$cpu), switched_cpu = median(changed$cpu),
               faster = sum(round(1000 * (changed$elapsed - current$elapsed)) < 0),
               cpu_faster = sum(round(1000 * (changed$cpu - current$cpu)) < 0))
  })
  z <- do.call(rbind, out)
  z[order(z$n, z$treated), ]
}

results <- rbind(data.frame(machine = "laptop", compare(a)),
                 data.frame(machine = "koelsch", compare(b)))
write.csv(results, "summary.csv", row.names = FALSE)
# Times are recorded in milliseconds. Treat equal displayed values as ties.
for (suffix in c("", "_cpu")) {
  delta <- results[[paste0("switched", suffix)]] - results[[paste0("current", suffix)]]
  print(table(results$machine, results$choice, sign(round(1000 * delta))))
}
