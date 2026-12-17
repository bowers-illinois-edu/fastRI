# One fresh R process per p-value. Both versions load the same libraries.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6L)
machine <- args[1]
package <- args[2]
engine <- args[3]
n <- as.integer(args[4])
m <- as.integer(args[5])
trial <- as.integer(args[6])
pkgload::load_all("../RIQITE", export_all = FALSE, helpers = FALSE, quiet = TRUE)
pkgload::load_all("../CMRSS_jake", export_all = FALSE, helpers = FALSE, quiet = TRUE)
source("dev/revdoor/exact.R")

methods <- list(list(name = "Wilcoxon", scale = FALSE),
                list(name = "Stephenson", s = 10, scale = FALSE))
run_test <- switch(paste(package, engine),
  "RIQITE native" = function(z, y) {
    RIQITE::pval_quantile(z, y, length(z), 0, method.list = methods[[2]], nperm = Inf)
  },
  "RIQITE revdoor" = function(z, y) {
    revdoor_riqite(z, y, methods[[2]])
  },
  "CMRSS native" = function(z, y) {
    CMRSS::comb_p_val_cre(z, y, length(z), 0, methods, nperm = Inf)
  },
  "CMRSS revdoor" = function(z, y) {
    revdoor_cmrss(z, y, methods)
  },
  stop("Unknown package or method")
)

# Treat the m highest even ranks. Warm up on different data so no sums
# from the timed design have been computed before the clock starts.
y <- seq_len(n)
z <- as.numeric(y %in% seq(n, by = -2, length.out = m))
invisible(run_test(rep(c(0, 1), 5), 1:10))
invisible(gc())
before <- peak_mib()
start <- elapsed_seconds()
p <- run_test(z, y)
seconds <- elapsed_seconds() - start
peak <- peak_mib()
stopifnot(is.finite(p), p > 0, p < 1, seconds > 0, peak >= before)
cat(sprintf("%s,%s,%s,%d,%d,%d,%d,%.17g,%.9f,%.4f,%.4f\n",
            machine, package, engine, n, m, trial, choose(n, m), p,
            seconds, before, peak))
