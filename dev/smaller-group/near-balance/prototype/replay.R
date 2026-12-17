# After timing, reconstruct each prototype run using assignment matrices.
# Limit each matrix to one million entries, as in the public generator.
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path("smaller", "lib", "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(63)
y <- as.numeric(3L - sample.int(5, 10000, replace = TRUE))
runs <- subset(read.csv("times.csv"), method == "prototype")
stopifnot(nrow(runs) == 36)
for (i in seq_len(nrow(runs))) {
  x <- runs[i, ]
  name <- paste(x$treated, x$B, x$seed, "prototype", sep = "-")
  stored <- readRDS(file.path("draws", paste0(name, ".rds")))
  set.seed(x$seed)
  draw <- complete_randomization_batches(10000, x$treated, x$B,
                                          sampler = "cpp_smaller")
  for (start in seq.int(1L, x$B, by = 100L)) {
    labels <- draw()
    index <- start:(start + 99L)
    stopifnot(all(colSums(labels) == x$treated),
              identical(drop(crossprod(labels, y)), stored[[1]][index]))
  }
  stopifnot(is.null(draw()), identical(.Random.seed, stored[[2]]))
}
cat("Reproduced", sum(runs$B), "ordered sums and", nrow(runs), "final random states\n")
