source("distance.R")
stopifnot(!file.exists("predictions.csv"), !file.exists("results.csv"),
          !file.exists("laptop.csv"), !file.exists("koelsch.csv"))
read_old <- function(file) {
  read.csv(if (file.exists(file)) { file } else { file.path("..", file) })
}
anchor <- read.csv(if (file.exists("initial-medians.csv")) {
  "initial-medians.csv"
} else {
  "../2048/initial-medians.csv"
})
old <- read_old(if (file.exists("comparison.csv")) { "comparison.csv" } else { "boundary/comparison.csv" })
p <- forecast(subset(anchor, n %in% 2048:2049), old)
write.csv(p, "predictions.csv", row.names = FALSE)
stopifnot(valid(read.csv("predictions.csv")))
print(table(p$previous, p$pick))
print(table(p$machine, p$n, p$pick != p$previous))
