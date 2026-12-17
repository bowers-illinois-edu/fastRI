library(fastRI)
source("predict.R")
source("cases.R")
source("choose.R")
host <- commandArgs(TRUE)[1]
stopifnot(host %in% c("laptop", "koelsch"), !file.exists(paste0(host, ".csv")))
ds <- cases()
direct <- setNames(lapply(methods, settings), methods)

source("measure.R")

phase <- vapply(ds, function(d) { d$phase }, character(1))
train <- do.call(rbind, lapply(names(ds)[phase == "training"], function(id) {
  measure(id, ds[[id]], direct, 2^24)
}))
stopifnot(all(train$method == train$rule), all(with(train, table(case, rule, position)) == 2),
          all(with(train, table(case, rule, trial)) == 1))
write.csv(train, paste0(host, "-train.csv"), row.names = FALSE)
x <- unique(train[c("case", "phase", "gap", "full", "small")])
for (name in methods) {
  part <- train[train$rule == name, ]
  x[[paste0("t_", name)]] <- tapply(part$seconds, part$case, median)[x$case]
}
choices <- do.call(rbind, lapply(c("size", "gap", "both"), function(name) {
  rule <- select_rule(x, grid_for(name))
  data.frame(host, rule = name, gap = rule[1], bytes = rule[2], ratio = rule[3],
             row.names = NULL)
}))
# Freeze the choices before measuring any validation case.
file <- paste0(host, "-rules.csv")
write.csv(choices, file, row.names = FALSE)
chosen <- read.csv(file)
configs <- direct
for (i in seq_len(nrow(chosen))) {
  configs[[chosen$rule[i]]] <- settings(unlist(chosen[i, c("gap", "bytes", "ratio")]))
}
print(chosen)
validation <- do.call(rbind, lapply(names(ds)[phase == "validation"], function(id) {
  measure(id, ds[[id]], configs, c(2^21, 2^24))
}))
write.csv(validation, paste0(host, ".csv"), row.names = FALSE)
message("finished")
