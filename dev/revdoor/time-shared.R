# Use the installed fastRI build, not the debug build from load_all().
for (path in c("../RIQITE", "../CMRSS_jake")) {
  pkgload::load_all(path, export_all = FALSE, helpers = FALSE)
}
library(fastRI)
stopifnot(packageVersion("fastRI") >= "0.0.0.9003")

# Only these callers need to know how RIQITE stores whole numbers.
shared_sums <- function(scores, m) {
  parts <- do.call(cbind, lapply(scores, unclass))
  sums <- exact_rank_sums(parts, m)
  group <- rep(seq_along(scores), vapply(scores, ncol, integer(1)))
  lapply(seq_along(scores), function(j) {
    digits <- sums[, group == j, drop = FALSE]
    RIQITE:::new_whole(RIQITE:::whole_carry(digits))
  })
}

methods <- list(list(name = "Wilcoxon", scale = FALSE),
                list(name = "Stephenson", s = 10, scale = FALSE))
riqite <- function(z, y, shared) {
  score <- null <- NULL
  if (shared) {
    score <- RIQITE::whole_scores(length(z), methods[[2]])
    null <- shared_sums(list(score), sum(z))[[1]]
  }
  RIQITE::pval_quantile(z, y, length(z), 0, method.list = methods[[2]],
                        score = score, stat.null = null, nperm = Inf)
}
cmrss <- function(z, y, shared) {
  null <- NULL
  if (shared) {
    scores <- lapply(methods, function(method) {
      CMRSS:::whole_rank_score(length(z), method)
    })
    null <- Map(CMRSS:::whole_null, shared_sums(scores, sum(z)), scores)
  }
  CMRSS::comb_p_val_cre(z, y, length(z), 0, methods, stat.null.mult = null,
                        nperm = Inf)
}

# Compare both versions in a single R session with each branch warmed
# up. Keep all preparation of the score vectors inside the timed call.
tests <- list(RIQITE = riqite, CMRSS = cmrss)
for (test in tests) {
  for (shared in c(FALSE, TRUE)) {
    for (m in c(4, 5)) {
      invisible(test(as.numeric(1:10 <= m), 1:10, shared))
    }
  }
}

reference <- read.csv("dev/revdoor/laptop.csv")
cat("package,n,m,trial,engine,p,seconds\n")
for (trial in 1:3) {
  for (design in list(c(16, 8), c(20, 8), c(20, 10))) {
    n <- design[1]
    m <- design[2]
    y <- seq_len(n)
    z <- as.numeric(y %in% seq(n, by = -2, length.out = m))
    for (package in names(tests)) {
      test <- tests[[package]]
      expected <- unique(reference$p[reference$package == package &
                                       reference$n == n & reference$m == m])
      for (shared in c(trial == 2, trial != 2)) {
        invisible(gc())
        # proc.time() rounds the shortest tests to zero on the laptop.
        start <- Sys.time()
        p <- test(z, y, shared)
        seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
        stopifnot(identical(p, expected), seconds > 0)
        engine <- if (shared) { "fastRI" } else { "native" }
        cat(sprintf("%s,%d,%d,%d,%s,%.17g,%.6f\n",
                    package, n, m, trial, engine, p, seconds))
      }
    }
  }
}
