# Compare the same build across computers before comparing elapsed times.
read_machine <- function(name) {
  x <- read.csv(paste0(name, ".csv"))
  ids <- c(outer(c(2047, 2048, 2049, 2304, 3072, 3840, 10923),
                 c(25, 40, 45), paste, sep = "-"), "mixed")
  expected <- expand.grid(id = ids, seed = 901:903, build = c("baseline", "candidate"),
                          stringsAsFactors = FALSE)
  keys <- names(expected)
  stopifnot(nrow(x) == nrow(expected), !anyDuplicated(x[keys]),
            nrow(merge(expected, x, by = keys)) == nrow(x),
            all(x$B == 10000), all(x$elapsed > 0), all(x$method == "rule"),
            all(abs(x$p - (1 + x$hits) / (1 + x$B)) < 1e-14))
  # write.table rounded one p-value differently at the last printed
  # digit. Verify the decimal against its exact numerator, then compare
  # the recomputed values, counts, ordered sums and RNG states exactly.
  exact <- (1 + x$hits) / (1 + x$B)
  stopifnot(all(abs(x$p - exact) <= 1e-15))
  x$p <- exact
  x[order(x$build, x$seed, x$id), ]
}

laptop <- read_machine("laptop")
koelsch <- read_machine("koelsch")
for (key in setdiff(names(laptop), c("elapsed", "cpu"))) {
  stopifnot(identical(laptop[[key]], koelsch[[key]]))
}

compare <- function(x) {
  a <- subset(x, build == "baseline")
  b <- subset(x, build == "candidate")
  stopifnot(identical(a$id, b$id), identical(a$seed, b$seed),
            identical(a$observed, b$observed))
  # The two corrections at 2048 have no change in random integers.
  same <- a$id %in% c("2048-40", "2048-45")
  stopifnot(all(a$hash[same] == b$hash[same]), all(a$rng[same] == b$rng[same]))
  d <- data.frame(id = a$id, units = a$units, treated = a$treated, old = a$elapsed,
                  new = b$elapsed, old_cpu = a$cpu, new_cpu = b$cpu,
                  faster = b$elapsed < a$elapsed)
  med <- aggregate(cbind(old, new, old_cpu, new_cpu) ~ id + units + treated, d, median)
  wins <- aggregate(faster ~ id, d, sum)
  z <- merge(med, wins, by = "id")
  z$ratio <- z$new / z$old
  z$cpu_ratio <- z$new_cpu / z$old_cpu
  z[order(z$units, z$treated), ]
}
out <- rbind(data.frame(machine = "laptop", compare(laptop)),
             data.frame(machine = "koelsch", compare(koelsch)))
write.csv(out, "summary.csv", row.names = FALSE)
print(out, digits = 4, row.names = FALSE)
