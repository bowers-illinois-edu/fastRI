library(testthat)
source("scores.R")
root <- commandArgs(TRUE)[1]
ds <- cases(root)

test_that("we use the observed treatment and rank outcomes within each site", {
  d <- get(load(file.path(root, "CMRSS_jake/data/electric_teachers.rda"))[1])
  for (v in c("gain", "Per.1")) {
    for (site in c("S4", "S5", "both")) {
      x <- d[d$Site %in% if (site == "both") { c("S4", "S5") } else { site }, ]
      keys <- if (site == "both") {
        c("rip_rank", "rip_distance", "rip_poly2", "cm_poly2")
      } else {
        c("rip_rank", "rip_distance", "rip_poly7", "cm_poly3", "cm_poly4",
          "cm_ramp5", "cm_top5", "cm_s4", "ri_wilcox", "ri_s6", "ri_s10")
      }
      for (key in keys) {
        a <- ds[[paste(site, v, key, sep = "_")]]
        expect_identical(a$z, as.integer(x$TxAny))
        expect_equal(as.character(a$b), x$Site)
        # Check the callers independently, including their different tie rules.
        # Cross-multiply all scores by ONE common factor for unequal sites.
        y <- x[[v]]
        reference <- ave(y, x$Site, FUN = function(w) {
          mid <- rank(w)
          r <- rank(w, ties.method = "first")
          n <- length(w)
          switch(key,
            rip_rank = 2 * mid,
            rip_distance = rowSums(abs(outer(2 * mid, 2 * mid, "-"))) * (14 * 17 / (n - 1)),
            rip_poly2 = 2 * mid * (16 * 19 / (n + 1)),
            rip_poly7 = (2 * mid)^6,
            cm_poly2 = r * (16 * 19 / (n + 1)),
            cm_poly3 = r^2, cm_poly4 = r^3,
            cm_ramp5 = pmax(r - n + 5, 0), cm_top5 = as.numeric(r > n - 5),
            cm_s4 = choose(r - 1, 3),
            ri_wilcox = r, ri_s6 = choose(r - 1, 5), ri_s10 = choose(r - 1, 9))
        })
        expect_true(all(a$y == trunc(a$y)))
        expect_true(max(a$y) > 0)
        expect_equal(a$y / max(a$y), reference / max(reference), tolerance = 1e-14)
      }
    }
  }
  expect_length(ds, 55)
  expect_error(integer_scores(c(0, 1.5), 2), "whole")
  expect_error(integer_scores(c(0, 2^52), 2), "range")
})

test_that("ties across treatment arms affect the inclusive probability", {
  # At S5, gains of 10 and 13.34 each occur in both arms.
  a <- ds$S5_gain_rip_rank
  b <- ds$S5_gain_ri_wilcox
  expect_equal(a$y[8], a$y[15])
  expect_lt(b$y[8], b$y[15])
  expect_false(isTRUE(all.equal(a$p, b$p)))
  expect_equal(ds$S4_gain_ri_wilcox$p, 1 / choose(18, 12))
  expect_equal(ds$ri_regression$p, 65 / 1770)
})

test_that("enumeration includes every tied assignment and respects block counts", {
  # Three ways to attain the observed score out of six assignments.
  expect_equal(reference_tail(c(1, 1, 3, 0, 2), c(1, 0, 0, 0, 1),
                              c(1, 1, 1, 2, 2)), 4 / 6)
  for (a in ds) {
    expect_true(a$p > 0 && a$p <= 1)
    if (length(unique(a$b)) == 1) {
      totals <- colSums(combn(a$y, sum(a$z)))
      expect_equal(a$p, mean(totals >= sum(a$y * a$z)), tolerance = 1e-13)
    }
  }
})

test_that("the full trial retains all seven sites and their treatment counts", {
  x <- get(load(file.path(root, "CMRSS_jake/data/electric_teachers.rda"))[1])
  for (key in c("all_gain_rip_rank", "all_gain_cm_wilcox")) {
    a <- ds[[key]]
    expect_equal(a$z, x$TxAny)
    expect_equal(a$b, x$Site)
    ties <- if (key == "all_gain_rip_rank") { "average" } else { "first" }
    r <- ave(x$gain, x$Site, FUN = function(w) { rank(w, ties.method = ties) })
    expect_equal(a$y / max(a$y), r / max(r))
  }
  # Check the independent full-distribution recurrence against enumeration.
  for (key in c("both_gain_rip_rank", "both_Per.1_rip_rank", "S5_gain_ri_wilcox")) {
    a <- ds[[key]]
    expect_lt(abs(rank_tail(a$y, a$z, a$b) / a$p - 1), 1e-12)
  }
})

test_that("the full-distribution check agrees at and just below the maximum", {
  # At the maximum only one assignment qualifies. One step below,
  # we can also swap the adjacent ranks at the cutoff in any one site.
  sizes <- c(18, 25, 36)
  treated <- c(12, 15, 25)
  y <- sequence(sizes)
  b <- rep(seq_along(sizes), sizes)
  z <- as.integer(y > (sizes - treated)[b])
  expect_equal(rank_tail(y, z, b) * prod(choose(sizes, treated)), 1,
               tolerance = 1e-12)
  z[6:7] <- c(1, 0)
  expect_equal(rank_tail(y, z, b) * prod(choose(sizes, treated)), 4,
               tolerance = 1e-12)
})

test_that("both machines will use the scores and probabilities we checked", {
  source("study.R")
  obs <- read_cases("scores.csv")
  expect_setequal(names(obs), names(ds))
  for (id in names(ds)) {
    for (field in c("b", "y", "z")) {
      expect_equal(obs[[id]][[field]], ds[[id]][[field]], tolerance = 0)
    }
    expect_lt(abs(obs[[id]]$p / ds[[id]]$p - 1), 1e-14)
  }
  expect_equal(ds$ri_regression$y, choose(0:59, 9), tolerance = 0)
  expect_equal(which(ds$ri_regression$z == 1), c(11, 60))
  for (key in c("all_gain_rip_rank", "all_gain_cm_wilcox")) {
    a <- ds[[key]]
    expect_lt(abs(rank_tail(a$y, a$z, a$b) / a$p - 1), 1e-12)
  }
})

test_that("each caller supplies scores in its own environment", {
  pkg <- callers(root)
  expect_false(identical(pkg$rip, pkg$cm))
  expect_false(identical(pkg$cm, pkg$ri))
  expect_false(identical(pkg$rip, pkg$ri))
  # Perturbing a live function would be unsafe in a package namespace.
  # Instead, disable it only in these private copies.
  functions <- c(rip = "riposte_rank", cm = "rank_score", ri = "whole_scores")
  for (id in names(functions)) {
    key <- functions[[id]]
    e <- pkg[[id]]
    expect_true(exists(key, e, inherits = FALSE))
    old <- e[[key]]
    assign(key, function(...) { stop("called scorer") }, envir = e)
    expect_error(cases(root, pkg), "called scorer")
    assign(key, old, envir = e)
  }
})

test_that("RIQITE itself agrees when we supply all 1770 assignments", {
  ri <- callers(root)$ri
  d <- ds$ri_regression
  zp <- combn(60, 2, function(i) { as.numeric(1:60 %in% i) })
  expect_equal(ri$pval_quantile(d$z, 1:60, k = 60, c = 0, switch = FALSE,
                               method.list = list(name = "Stephenson", s = 10),
                               Z.perm = zp), d$p)
})
