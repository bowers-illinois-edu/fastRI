source("study.R")
measurements <- function(host, folder) {
  x <- read.csv(file.path(folder, paste0(host, ".csv")))
  d <- summarize_times(x)
  d$run <- if (folder == ".") { "first" } else { "repeat" }
  d
}
first <- rbind(measurements("laptop", "."), measurements("koelsch", "."))
second <- rbind(measurements("laptop", "repeat"), measurements("koelsch", "repeat"))
stopifnot(identical(first$case, second$case), identical(first$host, second$host),
          identical(first$small, second$small), identical(first$peak, second$peak))
a <- subset(first, host == "laptop")
b <- subset(first, host == "koelsch")
stopifnot(identical(a$case, b$case), all(abs(a$p / b$p - 1) < 1e-11),
          all(b$small == 2 * a$small), identical(a$peak, b$peak))
write.csv(rbind(first, second), "medians.csv", row.names = FALSE)
for (host in c("laptop", "koelsch")) {
  for (fit in c("fits2", "fits16")) {
    use <- first$host == host & first[[fit]]
    ratios <- first$ratio[use]
    again <- second$ratio[use]
    print(data.frame(host, fit, cases = sum(use),
                     faster_array = sum(ratios > 1 & again > 1),
                     faster_map = sum(ratios < 1 & again < 1),
                     changed = sum((ratios > 1) != (again > 1)),
                     median_ratio = median(ratios)))
  }
}

# Descriptive summary after timing. Require the same direction and a
# ratio of at least 1.10 in both sessions on both computers.
ratios <- cbind(a$ratio, b$ratio, second$ratio[second$host == "laptop"],
                second$ratio[second$host == "koelsch"])
stopifnot(all(is.na(ratios) == !a$fits16))
fast <- apply(ratios, 1, function(r) {
  if (anyNA(r)) { return("map only") }
  if (all(r >= 1.1)) { return("small") }
  if (all(r <= 1 / 1.1)) { return("map") }
  "neither consistently 1.10x"
})
print(table(fast))
for (method in c("small", "map", "map only")) { print(a$case[fast == method]) }
