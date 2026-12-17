library(fastRI)
source("predict.R")
source("cases.R")
source("choose.R")
host <- commandArgs(TRUE)[1]
source("measure.R")
source("stress.R")
ds <- c(stress_cases(), equal_bytes())
direct <- setNames(lapply(methods, settings), methods)
file <- paste0(host, "-rules.csv")
stopifnot(file.exists(file), !file.exists(paste0(host, "-stress.csv")))
chosen <- read.csv(file)
configs <- direct
for (i in seq_len(nrow(chosen))) {
  configs[[chosen$rule[i]]] <- settings(unlist(chosen[i, c("gap", "bytes", "ratio")]))
}
print(chosen)
validation <- do.call(rbind, lapply(names(ds), function(id) {
  measure(id, ds[[id]], configs, c(2^21, 2^24))
}))
write.csv(validation, paste0(host, "-stress.csv"), row.names = FALSE)
message("finished")
