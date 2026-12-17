source("scores.R")
ds <- cases(commandArgs(TRUE)[1])
# No teacher identifiers, raw outcomes or external packages on the timing path.
rows <- lapply(names(ds), function(id) {
  a <- ds[[id]]
  data.frame(case = id, y = a$y, z = a$z, b = a$b, p = sprintf("%.17g", a$p))
})
write.csv(do.call(rbind, rows), "scores.csv", row.names = FALSE, quote = FALSE)
