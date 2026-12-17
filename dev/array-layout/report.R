source("summary.R")
files <- c("laptop-1.csv", "laptop-2.csv", "koelsch-1.csv", "koelsch-2.csv")
x <- do.call(rbind, lapply(files, read.csv))
s <- compare_layouts(x)
tab <- decisions(s)
write.csv(s, "medians.csv", row.names = FALSE)
write.csv(tab, "decisions.csv", row.names = FALSE)
print(with(tab, table(budget, reduced, winner)))
print(with(tab, table(budget, reduced, policy)))
# A zero byte count means the package used the map. The 55 cases all
# need a table, as checked in test-layout.R.
one <- subset(s, session == 1)
print(with(one, table(host, budget, reduced, full_bytes > 0, small_bytes > 0)))
original <- subset(s, !reduced)
print(subset(tab, !reduced & (winner %in% c("full", "small") |
                               policy %in% c("full", "small"))), row.names = FALSE)
print(subset(original, startsWith(case, "all_") | case == "S4_Per.1_ri_s6"),
      digits = 5, row.names = FALSE)
