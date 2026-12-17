# Reuse the worker's mixed design and setup. Its unprofiled run supplies
# a result to check after profiling. Keep timing and profiling separate.
source("dev/cmrss-benchmark/blocked-worker.R")
stopifnot(design == "mixed", sampler == "native", scores == "polynomial1")
profile <- tempfile()
set.seed(seed)
Rprof(profile, interval = 0.005)
s <- build(c(2, 3), sizes)
tr <- native_test(z, y, s)
co <- native_test(1 - z, -y, s)
limits <- CMRSS::com_block_conf_quant_larger(
  z, y, block, set = "all", methods.list.all = s,
  opt.method = "ILP_highs", comb.method = combination,
  null.max = B, alpha = 0.1, tol = 0.01
)
Rprof(NULL)
stopifnot(identical(fit$p.value, min(1, 2 * min(tr, co))),
          identical(fit$lower, limits))
lines <- readLines(profile)[-1L]
# Each entry includes the functions called inside it. Several of these
# entries can occur in the same sample.
count <- function(name) {
  sum(grepl(name, lines, fixed = TRUE))
}
row <- data.frame(seed, samples = length(lines),
                  limits = count("com_block_conf_quant_larger"),
                  scoring = count("com_null_dist_block"),
                  rank_matrices = count("comb_matrix_block"),
                  optimization = count("solve_optimization"),
                  highs = count("highs::highs_solve"))
stopifnot(all(row[-1] > 0))
print(row)
write.csv(row, output, row.names = FALSE)
