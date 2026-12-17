# Verify each host's own CSV spelling against R on that host.
# The worker checks equality before printing each record.
x <- read.csv("results.csv", colClasses = c(p = "character"))
x <- subset(x, task == "test")
stopifnot(nrow(x) == 1888L)
library(digest)
for (B in c(1000, 10000)) {
  hits <- 0:B
  p <- (1 + hits) / (1 + B)
  txt <- capture.output(write.table(data.frame(p), row.names = FALSE, col.names = FALSE))
  rows <- x[x$B == B, ]
  stopifnot(nrow(rows) == 944L, identical(rows$p, txt[rows$hits + 1L]))
  cat(B, digest(p, algo = "sha256", serializeVersion = 2),
      digest(txt, algo = "sha256", serializeVersion = 2), "\n")
  if (B == 1000) {
    print(data.frame(hits = c(470, 520), binary = sprintf("%a", p[c(471, 521)]),
                     csv = txt[c(471, 521)]))
  }
}
