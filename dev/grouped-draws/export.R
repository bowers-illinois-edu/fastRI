# Preserve all original text. Retrieve probabilities from the measured
# R objects rather than calculating them again from the tail counts.
x <- read.csv("results.csv", colClasses = "character", na.strings = NULL)
x$p_printed <- x$p
x$p_hex <- NA_character_
for (i in which(x$task == "test")) {
  file <- file.path("measured", paste0(x$session[i], ".rds"))
  result <- readRDS(file)$result
  stopifnot(result$draws == as.integer(x$B[i]), result$hits == as.integer(x$hits[i]),
            result$ties == as.integer(x$ties[i]))
  # Some R builds lose the last bit even with 17 decimal digits.
  # Keep p for numeric import and p_hex for literal text comparisons.
  x$p[i] <- sprintf("%a", result$p)
  x$p_hex[i] <- sprintf("%a", result$p)
}
write.csv(x, "precise.csv", row.names = FALSE, quote = FALSE)
