# This prototype depends on the local packages' whole-number representation.
# Keep the compiled code in a scratch directory shared by the timing runs.
header_dir <- normalizePath(Sys.getenv("REVDOOR_DIR"), mustWork = TRUE)
stopifnot(file.exists(file.path(header_dir, "revdoor.hpp")))
Sys.setenv(PKG_CPPFLAGS = paste(Sys.getenv("PKG_CPPFLAGS"), "-I", shQuote(header_dir)))
Rcpp::sourceCpp("dev/revdoor/exact.cpp", cacheDir = file.path(header_dir, "cache"),
                env = environment())

revdoor_sums <- function(n, m, scores) {
  stopifnot(m >= 2, m < n, m == floor(m), n == floor(n),
            all(vapply(scores, RIQITE::is_whole, logical(1))))
  RIQITE:::whole_capacity_check(m)
  count <- choose(n, m)
  stopifnot(is.finite(count), count <= .Machine$integer.max)
  pieces <- enumerate_pieces(n, m, scores, count)
  lapply(pieces, function(x) {
    RIQITE:::new_whole(RIQITE:::whole_carry(x))
  })
}

revdoor_riqite <- function(z, y, method) {
  n <- length(z)
  scores <- RIQITE::whole_scores(n, method)
  sums <- revdoor_sums(n, sum(z), list(scores))[[1]]
  # RIQITE switches labels and complements the supplied sums itself
  # when the treated group is smaller. Supply the original treatment sums.
  RIQITE::pval_quantile(z, y, n, 0, method.list = method, score = scores,
                        stat.null = sums, nperm = Inf)
}

revdoor_cmrss <- function(z, y, methods) {
  n <- length(z)
  scores <- lapply(methods, function(method) {
    CMRSS:::whole_rank_score(n, method)
  })
  sums <- revdoor_sums(n, sum(z), scores)
  # Keep sorting, comparison of ties and calibration inside CMRSS.
  null <- Map(CMRSS:::whole_null, sums, scores)
  CMRSS::comb_p_val_cre(z, y, n, 0, methods, stat.null.mult = null, nperm = Inf)
}
