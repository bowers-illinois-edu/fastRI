# Should CMRSS use fastRI for blocked experiments?

I would keep the current sampler as the default in CMRSS. With fastRI
we saved time in all four Koelsch repeats for pairs and for larger
blocks but only one of four for mixed blocks. Changing the sampler
can also change a confidence limit for the same seed.

## The combined test and all lower limits

I tested whether the 60th smallest effect was at most zero. I computed
simultaneous 90 percent lower limits for all 64 ordered effects.
I drew 10,000 assignments for each treatment labeling for the test
and again for the limits. We treated 32 units in each study.

- In the paired study we treated one unit in each of 32 pairs.
- In the mixed study we had 16 pairs. In the other blocks we treated
  1 of 4, 3 of 4, 2 of 8 and 10 of 16.
- In the study with larger blocks we treated 4 of 16, 12 of 16 and
  16 of 32.

I used one dataset per design. I combined polynomial scores across
blocks before taking the maximum. Each cell gives the median for
unmodified CMRSS followed by the median with fastRI over seeds
601 through 604. I used fastRI's `cpp_pairs` with pairs or mixed
blocks and `cpp` with larger blocks.

| Study | Laptop seconds | Laptop peak MiB | Koelsch seconds | Koelsch peak MiB |
| --- | ---: | ---: | ---: | ---: |
| Pairs | 1.05 / 1.05 | 276 / 278 | 8.82 / 8.53 | 258 / 251 |
| Mixed | 1.34 / 1.34 | 278 / 280 | 9.13 / 9.04 | 262 / 252 |
| Larger | 1.20 / 1.13 | 284 / 285 | 7.73 / 7.16 | 258 / 254 |

The load on Koelsch varied during the original runs. I report the
repeat on one CPU with the two versions running back to back in
alternating order. Peak memory includes R startup. All 10,000 draws
fit in one batch, so we learned little about memory use in larger studies.

The [full table](../dev/cmrss-benchmark/blocked.md#original-timings-for-all-three-score-choices)
also gives the original timings for Stephenson scores and for
polynomial scores with a maximum within each block. CMRSS 0.2.26
requires a polynomial degree to compute the latter statistic.

## Where we spent time

In the mixed laptop study the full calculation took 1.3430 seconds
with CMRSS and 1.3435 with fastRI. I also timed the two samplers
with identical scoring code. Median time to prepare scores, draw
and score all four sets of assignments fell from 0.0565 to 0.0310
seconds.

In four separate runs of unmodified CMRSS I used R to record the
functions running every 0.005 seconds of CPU time. I found
`highs::highs_solve()` in 656 of 774 samples (85 percent).
I found the function that draws and scores assignments in 26 of
774 samples (3 percent).

In `CMRSS_SRE.R` at lines 1290-1299 we solve the optimization problem
at both ends of an interval. Then `uniroot()` requests both solutions
again. We already reuse those two values for complete randomization
in `CMRSS_CRE.R` at line 768.

## Reproducibility

All 421 test expectations passed on each machine. When we supplied
identical assignments we reproduced the null statistics, p-values and
every lower limit. With fresh draws the same seed can give different
answers. In the mixed study at seed 603 the polynomial test combining
across blocks first gave 0.3092 with CMRSS and 0.3134 with fastRI.
In the larger blocks at that seed, the same test gave a p-value of
one with both samplers. The lower limit for the 60th effect was
-0.50 with CMRSS and -0.51 with fastRI.

For each design and score choice I ran direct CMRSS and both
samplers with the same scoring code. That gave 3 designs x 3 score
choices x 3 versions x 4 seeds = 108 runs per machine. For every run the machines
agreed on the p-value, number of finite limits and limits for the
60th and 64th effects. The 24 Koelsch repeats reproduced those
results. The [scripts and data](../dev/cmrss-benchmark/blocked.md)
are in `dev/cmrss-benchmark/`.

I left the reviewed tests and memo for Claude in
`~/repos/CMRSS_jake/memos/fastRI-sre-endpoints/`. CMRSS 0.2.26
returned the expected limits but repeated the endpoint evaluations.

Should the CMRSS team reuse those values in the blocked searches?
