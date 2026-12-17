# Recreate the figure for the memo from the verified medians.
# Run with Rscript --vanilla chart.R. For a quick image preview use
# Rscript --vanilla chart.R preview to write a PNG instead.
d <- subset(read.csv("summary.csv"), B == 10000 & machine != "laptop-repeat")
stopifnot(nrow(d) == 64, !anyDuplicated(d[c("machine", "treated")]))
series <- c("direct", "fair", "eighths", "libcoin")
colors <- c("#955324", "#3555A5", "#00826F", "#222D3C")
styles <- c(1, 1, 1, 2)
symbols <- c(15, 17, 16, NA)
key <- c("One at a time", "Start at 1/2", "Start at 3/8", "libcoin")
if (identical(commandArgs(TRUE), "preview")) {
  png("preview.png", width = 1200, height = 870, res = 120, type = "cairo")
} else {
  svglite::svglite("range.svg", width = 10, height = 7.25, bg = "white")
}
par(mfrow = c(2, 2), mar = c(2.8, 3.3, 2.1, 1.1), oma = c(2.5, 2.5, 5.1, 0.7),
    family = "sans", fg = "#172534", col.axis = "#344658", las = 1,
    mgp = c(2, 0.5, 0), xaxs = "i", yaxs = "i", cex = 0.95)
for (host in c("laptop", "koelsch")) {
  trials <- d[d$machine == host, ]
  # The two panels on the same row have the same vertical scale.
  ticks <- pretty(c(0, max(as.matrix(trials[series]))), n = 5)
  for (arm in c("treated", "controls")) {
    low <- arm == "treated"
    values <- trials[(trials$treated < 5000) == low, ]
    share <- pmin(values$treated, 10000 - values$treated) / 100
    stopifnot(setequal(share, 30:45))
    values <- values[order(share), ]
    x <- 30:45
    plot.new()
    plot.window(xlim = c(29.6, 45.4), ylim = c(0, max(ticks) * 1.03))
    rect(39.55, 0, 40.45, max(ticks), col = "#EAF0F5", border = NA)
    abline(h = ticks, col = "#DCE4EA", lwd = 0.9)
    axis(2, at = ticks, lwd = 0, cex.axis = 0.95)
    at <- c(30, 32, 34, 36, 38, 40, 42, 45)
    axis(1, at = at, labels = paste0(at, "%"), lwd = 0, cex.axis = 0.9)
    for (i in seq_along(series)) {
      lines(x, values[[series[i]]], col = colors[i], lwd = 2.2,
            lty = styles[i], type = "o", pch = symbols[i], cex = 0.67)
    }
    name <- if (host == "laptop") { "Laptop" } else { "Koelsch" }
    side <- if (low) { "Fewer treated units" } else { "Fewer control units" }
    title(main = paste(name, "/", side),
          adj = 0, line = 0.6, cex.main = 1.08)
  }
}
mtext("Seconds per test", side = 2, outer = TRUE, line = 0.8, las = 0, cex = 1)
mtext("Percentage of all units in the smaller group", side = 1, outer = TRUE,
      line = 0.4, cex = 1)
mtext("Time for one upper-tail test with 10,000 assignments of 10,000 units",
      side = 3, outer = TRUE, line = 3.2, cex = 1.22, font = 2)
par(fig = c(0, 1, 0, 1), mar = rep(0, 4), oma = rep(0, 4), new = TRUE)
plot.new()
legend(0.5, 0.913, legend = key, col = colors, lwd = 2.3, lty = styles,
       pch = symbols, horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0.5,
       cex = 1.05, x.intersp = 0.65)
invisible(dev.off())
