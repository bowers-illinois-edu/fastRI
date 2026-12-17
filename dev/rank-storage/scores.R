source("reference.R")

# Use the sibling checkouts even when installed versions differ.
callers <- function(root) {
  read_code <- function(repo, files) {
    env <- new.env(parent = globalenv())
    for (f in files) {
      sys.source(file.path(root, repo, "R", paste0(f, ".R")), envir = env)
    }
    env
  }
  list(rip = read_code("riposte", c("representations", "poly-ranks", "exact-scores")),
       cm = read_code("CMRSS_jake", c("CMRSS_CRE", "CMRSS_SRE", "whole_sums")),
       ri = read_code("RIQITE", c("whole_numbers", "whole_number_methods",
                                  "rank_sum_helpers", "RI_Quantile_20220919")))
}

integer_scores <- function(x, m) {
  if (any(!is.finite(x) | x != trunc(x))) { stop("Expected whole scores") }
  if (m * max(abs(x)) >= 2^53) { stop("Outside exact sum range") }
  as.double(x)
}

# RIQITE stores base 2^32 digits. Check the range before converting to
# doubles. The regression example needs more than one digit.
ri_scores <- function(ri, y, s = NULL) {
  method <- if (is.null(s)) { list(name = "Wilcoxon") } else {
    list(name = "Stephenson", s = s)
  }
  pieces <- unclass(ri$default_score(length(y), method))
  stopifnot(ncol(pieces) <= 2)
  x <- pieces[, 1]
  if (ncol(pieces) == 2) {
    stopifnot(all(pieces[, 2] < 2^21))
    x <- x + 2^32 * pieces[, 2]
  }
  x[rank(y, ties.method = "first")]
}

site_scores <- function(pkg, y, z, paired_sites) {
  rip <- pkg$rip
  cm <- pkg$cm
  n <- length(y)
  # All sites need the same multiplier. Denominators depend on site
  # size, so for S4 and S5 take products using BOTH sizes (18 and 15).
  v <- gmp::as.bigq(rip$riposte_rank(y))
  dist <- rip$riposte_exact_mean_dist(v)
  scale <- if (paired_sites) { 16 * 19 } else { n + 1 }
  width <- if (paired_sites) { 14 * 17 } else { n - 1 }
  out <- list(rip_rank = as.numeric(2 * v),
              rip_distance = as.numeric(2 * width * dist))
  # Match each exact fraction to the ordinary representation.
  stopifnot(isTRUE(all.equal(as.numeric(dist), rip$riposte_mean_rank_dist(y))))
  degree <- if (paired_sites) { 2 } else { 7 }
  f <- rip$riposte_poly_reps(degree)[[1]]
  poly <- attr(f, "exact_scores")(gmp::as.bigq(rank(y)))
  stopifnot(isTRUE(all.equal(as.numeric(poly), f(y))))
  out[[paste0("rip_poly", degree)]] <- as.numeric(poly * gmp::as.bigz(2 * scale)^(degree - 1))

  # With k = n and c = 0 CMRSS ranks the unchanged outcomes.
  r <- rank(y, ties.method = "first")
  stopifnot(all(r[z == 1] == cm$treated_ranks_under_hypothesis(z, y, n, 0)))
  cm_score <- function(name, multiplier, ...) {
    spec <- list(name = name, scale = FALSE, ...)
    cm$rank_score(n, spec)[r] * multiplier
  }
  power <- function(degree) {
    x <- cm_score("Polynomial", scale^(degree - 1), r = degree, std = TRUE)
    # Ask CMRSS for the undivided powers. Use the normalized form only
    # to check that the denominator was restored in the right proportion.
    whole <- cm_score("Polynomial", 1, r = degree, std = FALSE)
    whole <- whole * (scale / (n + 1))^(degree - 1)
    stopifnot(isTRUE(all.equal(x, whole)))
    whole
  }
  if (paired_sites) {
    out$cm_poly2 <- power(2)
    return(out)
  }
  out$cm_poly3 <- power(3)
  out$cm_poly4 <- power(4)
  out$cm_ramp5 <- cm_score("Ramp", 5, j = 5)
  out$cm_top5 <- cm_score("TopCount", 1, j = 5)
  out$cm_s4 <- cm_score("Stephenson", 1, s = 4, divide_by_top = FALSE)
  out$ri_wilcox <- ri_scores(pkg$ri, y)
  out$ri_s6 <- ri_scores(pkg$ri, y, 6)
  out$ri_s10 <- ri_scores(pkg$ri, y, 10)
  out
}

cases <- function(root, pkg = callers(root)) {
  data <- new.env()
  file <- file.path(root, "CMRSS_jake/data/electric_teachers.rda")
  x <- data[[load(file, envir = data)[1]]]
  ds <- list()
  add <- function(name, scores, z, b, tail = reference_tail) {
    y <- integer_scores(scores, sum(z))
    ds[[name]] <<- list(y = y, z = as.integer(z), b = as.character(b), p = tail(y, z, b))
  }
  for (v in c("gain", "Per.1")) {
    for (site in c("S4", "S5", "both")) {
      both <- site == "both"
      ids <- if (both) { c("S4", "S5") } else { site }
      d <- x[x$Site %in% ids, ]
      groups <- split(seq_len(nrow(d)), d$Site)
      # With weight = treated count CMRSS adds the site sums directly.
      block <- pkg$cm$summary_block(d$TxAny, d$Site)
      stopifnot(all(pkg$cm$weight_scheme(block) == block$mb))
      sets <- lapply(groups, function(i) {
        site_scores(pkg, d[[v]][i], d$TxAny[i], both)
      })
      for (key in names(sets[[1]])) {
        scores <- numeric(nrow(d))
        for (j in seq_along(groups)) { scores[groups[[j]]] <- sets[[j]][[key]] }
        add(paste(site, v, key, sep = "_"), scores, d$TxAny, d$Site)
      }
    }
  }
  mid <- ave(x$gain, x$Site, FUN = pkg$rip$riposte_rank)
  first <- ave(x$gain, x$Site, FUN = function(y) {
    pkg$cm$rank_score(length(y), list(name = "Wilcoxon"))[rank(y, ties.method = "first")]
  })
  add("all_gain_rip_rank", 2 * mid, x$TxAny, x$Site, rank_tail)
  add("all_gain_cm_wilcox", first, x$TxAny, x$Site, rank_tail)
  add("ri_regression", ri_scores(pkg$ri, 1:60, 10), 1:60 %in% c(11, 60), rep("R", 60))
  ds
}
