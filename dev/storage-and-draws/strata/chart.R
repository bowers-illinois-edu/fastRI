# Elapsed milliseconds for the calls actually timed, including the
# decision within every stratum. No interpolation across the gap.
d <- subset(read.csv("summary.csv"), B == 10000 & machine != "laptop-repeat" & !is.na(width))
stopifnot(nrow(d) == 232, !anyDuplicated(d[c("machine", "id")]))
methods <- c("current", "libcoin", "rule")
colors <- c("#9F5724", "#303A4C", "#007E73")
key <- c("cpp_auto", "libcoin", "Proposed rule")
line <- c(1, 2, 1)
point <- c(15, NA, 16)
preview <- identical(commandArgs(TRUE), "preview")
if (preview) {
  png("preview.png", width = 1200, height = 1080, res = 120, type = "cairo")
} else {
  svglite::svglite("strata.svg", width = 10, height = 9, bg = "white")
}
par(mfrow = c(4, 2), mar = c(2, 3.8, 1.8, 1.1), oma = c(2.8, 2.2, 5, 0.7),
    family = "sans", fg = "#172534", col.axis = "#344658", las = 1,
    mgp = c(2, 0.45, 0), xaxs = "i", yaxs = "i", cex = 0.96)
for (n in c(60, 100, 500, 1000)) {
  blocks <- c("60" = 16, "100" = 10, "500" = 2, "1000" = 2)
  for (host in c("laptop", "koelsch")) {
    v <- d[d$machine == host & d$width == n, ]
    x <- 100 * v$count / n
    seconds <- as.matrix(v[methods])
    ticks <- pretty(c(0, 1000 * max(seconds)), n = 3)
    plot.new()
    plot.window(xlim = c(28.5, 71.5), ylim = c(0, max(ticks) * 1.04))
    rect(45.5, 0, 54.5, max(ticks), col = "#F3F6F9", border = NA)
    abline(h = ticks, col = "#DCE4EA", lwd = 0.8)
    axis(2, at = ticks, lwd = 0, cex.axis = 0.88)
    at <- c(30, 35, 40, 45, 55, 60, 65, 70)
    axis(1, at = at, labels = paste0(at, "%"), lwd = 0, cex.axis = 0.88)
    for (side in list(which(x <= 45), which(x >= 55))) {
      index <- side[order(x[side])]
      for (i in seq_along(methods)) {
        lines(x[index], 1000 * seconds[index, i], col = colors[i], lwd = 2,
              lty = line[i], type = "o", pch = point[i], cex = 0.6)
      }
    }
    name <- if (host == "laptop") { "Laptop" } else { "Koelsch" }
    title(main = paste(name, "/", blocks[as.character(n)], "strata of", n),
          adj = 0, line = 0.45, cex.main = 1.03)
  }
}
mtext("Milliseconds per test", side = 2, outer = TRUE, line = 0.6, las = 0, cex = 1)
mtext("Percentage treated in each stratum", side = 1, outer = TRUE,
      line = 0.6, cex = 1)
mtext("Time for one upper-tail test with 10,000 assignments", side = 3,
      outer = TRUE, line = 3.1, cex = 1.22, font = 2)
par(fig = c(0, 1, 0, 1), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
plot.new()
legend(0.5, 0.933, legend = key, col = colors, lwd = 2.3, lty = line,
       pch = point, horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0.5,
       cex = 1.05, x.intersp = 0.8)
invisible(dev.off())
