source("dev/cmrss-benchmark/load-patch.R")
joint_min_p <- load_cmrss_patch("min_p_multiple_rank_sum",
                                c("shared-ranks.patch", "joint-observed.patch"))

joint_observed <- local({
  dll <- dyn.load(Sys.getenv("JOINT_OBSERVED_LIB"))
  symbol <- getNativeSymbolInfo("joint_observed", PACKAGE = dll)
  function(ranks, scores) {
    .Call(symbol, ranks, scores)
  }
})
