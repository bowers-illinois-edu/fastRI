# Combine the eight individually checked runs for one machine.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
files <- list.files(args[1], pattern = "^full-[0-9]+-[0-9]+-[0-9]+[.]csv$",
                    full.names = TRUE)
x <- do.call(rbind, lapply(files, read.csv))
stopifnot(nrow(x) == 8, all(table(x$n, x$draws, x$seed) == 1),
          setequal(x$n, c(10000, 100000)), setequal(x$draws, c(1000, 10000)),
          setequal(x$seed, 901:902), all(abs(x$p - (x$hits + 1)/(x$draws + 1)) < 1e-12))
x <- x[order(x$n, x$draws, x$seed), ]
write.csv(x, args[2], row.names = FALSE)
print(aggregate(cbind(RItools, fastperm) ~ n + draws, x, mean))
