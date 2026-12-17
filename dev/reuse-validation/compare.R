# Keep the 5% and three-of-four criterion from the earlier study.
compare_three <- function(x) {
  stopifnot(nrow(x) == 12L, length(unique(x$id)) == 1L,
            length(unique(x$B)) == 1L, !anyDuplicated(x[c("build", "seed")]))
  elapsed <- function(build) {
    g <- x[x$build == build, ]
    stopifnot(nrow(g) == 4L, setequal(g$seed, x$seed))
    g$elapsed[order(g$seed)]
  }
  old <- elapsed("baseline")
  rule <- elapsed("rule")
  reuse <- elapsed("reuse")
  data.frame(baseline = median(old), rule = median(rule), reuse = median(reuse),
             wins_baseline = sum(rule < old), wins_reuse = sum(rule < reuse),
             beats_baseline = benefit(old, rule), beats_reuse = benefit(reuse, rule),
             reuse_beats_baseline = benefit(old, reuse),
             baseline_beats_rule = benefit(rule, old),
             reuse_beats_rule = benefit(rule, reuse))
}

compare_both <- function(x, y) {
  stopifnot(setequal(x$seed, y$seed), setequal(x$id, y$id), setequal(x$B, y$B))
  a <- compare_three(x)
  b <- compare_three(y)
  data.frame(id = x$id[1], B = x$B[1], both = a$beats_baseline && b$beats_baseline,
             always = a$reuse_beats_baseline && b$reuse_beats_baseline,
             setNames(a, paste0(names(a), "_laptop")),
             setNames(b, paste0(names(b), "_koelsch")))
}
