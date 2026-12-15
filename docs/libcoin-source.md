# Why try computing the treated sum during each draw?

I recommend testing whether we can save time by adding treated outcomes
as we select units. We would keep the current sampler for callers who
need the assignments themselves.

## Where we spend time

I timed 10,000 draws with one outcome and 25 treated in each of 2,000
blocks of 50. I reversed the order of the runs for the second seed.
Each entry is elapsed time in seconds.

| Seed | fastRI prototype, assignments only | fastRI prototype, full test | libcoin, full test |
| --- | ---: | ---: | ---: |
| 901 | 10.123 | 12.000 | 7.815 |
| 902 | 10.133 | 12.028 | 7.808 |

For seed 901, the extra time for scoring and computing the p-value
was about 12.000 - 10.123 = 1.877 seconds. Even if we saved all of
that time, we would still need to save 10.123 - 7.815 = 2.308 seconds
while generating assignments. The two packages use different draws
and different conventions for Monte Carlo p-values.

## How libcoin handles a draw

I cloned the CRAN mirror of libcoin 1.0-13, the installed version.
These line numbers refer to ~/src/libcoin/src/libcoin.c.

- At lines 7214-7268 libcoin groups rows by block once. It reuses
  two work vectors. For each draw it shuffles indices within blocks,
  then computes the statistic in a separate loop.
- At lines 5602-5676 libcoin copies the indices into a work vector.
  It picks a position among the remaining rows with one uniform draw.
  It fills that position with the last remaining index.
- At lines 2488-2504 libcoin multiplies each fixed treatment indicator
  by the outcome at the shuffled index. It saves one sum per draw.

In dev/outcome-tests/decode.cpp we draw one random subset number per
block. We decode that number in groups of ten rows. For each group we
find the treated count, then divide to identify the selected rows.
We write a zero or one for every row. R reads those values again in
crossprod(). Across the run we write 100,000 x 10,000 x 8 bytes = 8 GB
of assignment values in batches of 8 MB each.

Jake approved the experiment. See docs/direct-sums.md for the
comparison with both methods compiled at -O2 and a problem with ties.
