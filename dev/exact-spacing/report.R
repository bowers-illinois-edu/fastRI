# Compare probabilities with R's Wilcoxon probabilities on both machines.
data <- rbind(read.csv("laptop.csv"), read.csv("koelsch.csv"))
expected <- expand.grid(host = c("laptop", "koelsch"), case = c("cutoff", "extreme"),
                        step = c(1, 8, 32, 2^32 + 1), trial = 1:6,
                        name = c("original", "reduced"), stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(data[names(expected)]), nrow(data) == nrow(expected),
          nrow(merge(expected, data, by = names(expected))) == nrow(data),
          all(abs(data$fit.p.value / data$p - 1) < 1e-10),
          all(data$elapsed > 0), all(is.finite(data$elapsed)))
out <- aggregate(elapsed ~ host + case + step + name + fit.storage + fit.array_bytes,
                 data, median)
write.csv(out, "summary.csv", row.names = FALSE)
print(out, row.names = FALSE, digits = 5)
