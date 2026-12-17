source("dev/cmrss-benchmark/load-patch.R")

# Keep the earlier optimizations in both versions of this comparison.
ordered_limits <- load_cmrss_patch("com_conf_quant_larger_trt",
                                   c("endpoints.patch", "order-limits.patch"))
ordered_min_p <- load_cmrss_patch("min_p_multiple_rank_sum",
                                  c("shared-ranks.patch", "joint-observed.patch",
                                    "order-minimum.patch"))
