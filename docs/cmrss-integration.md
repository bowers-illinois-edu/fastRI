# Proposed CMRSS integration with fastRI

The [draft for the CMRSS maintainers](cmrss-proposal.md) covers the
five changes and a separate option to use fastRI.

I recommend proposing the three R changes and both C++ changes
with [CMRSS's own sampler](cmrss-sampler.md) first. We reproduced
the combined test and all 500 lower limits for each seed on both
machines. With seed 602 we reproduced the lower limit of -3.92
for the 37th effect. In the [comparison with fastRI](cmrss-three-way.md)
we obtained `-Inf` for that limit with the same seed.

## What we can propose now

For complete randomization with whole-number Stephenson scores,
CMRSS could call `fastRI::sample_rank_sums()` in `null_stats_cre()`.
We can keep the sums for all scores in draw order without storing
the assignment matrix.

I would let users opt in. Switching samplers can change the draws
for the same seed. I would keep the current calculation for supplied
assignments, other scores and stratified experiments.

We can propose five changes independently of the sampler. For each
treatment labeling, CMRSS can sort the original outcomes once when
computing the limits. For each limit, CMRSS can reuse the values at
the ends of the search interval.
For each hypothesis, CMRSS can rank the treated units once for all
four scores and compute all four observed sums in one C++ call.
For each score, CMRSS can use the C++ search to include every null
sum at least as large as the observed sum.

We timed one synthetic experiment with 500 units. For each comparison
on Koelsch we used the same draws from fastRI in both versions. We
timed each pair separately, so we compare times only within rows.

| Change | Median seconds before | Median seconds after |
| --- | ---: | ---: |
| [Reuse endpoints](cmrss-profile.md) | 31.614 | 24.697 |
| [Share ranks](cmrss-shared-ranks.md) | 24.363 | 16.992 |
| [Search in C++](cmrss-whole-tail.md) | 16.786 | 6.477 |
| [Compute observed sums together](../dev/cmrss-benchmark/joint-observed.cpp) | 6.406 | 3.436 |
| [Reuse the original order](cmrss-treated-order.md) | 3.482 | 2.190 |

## One call for the four observed sums

We compared four calls to `RIQITE::whole_sums()` with one C++ call
that adds the scores at the treated ranks directly. We kept the C++
search in both versions. We used seeds 601, 602 and 603. For each
seed we drew 10,000 assignments for each treatment labeling for the
test and again for the limits.

| Machine | Median seconds with four calls | Median seconds with one call | Reduction |
| --- | ---: | ---: | ---: |
| [Laptop](../dev/cmrss-benchmark/joint-observed-laptop.csv) | 1.711 | 0.956 | 1 - 0.956 / 1.711 = 44.1% |
| [Koelsch](../dev/cmrss-benchmark/joint-observed-koelsch.csv) | 6.406 | 3.436 | 1 - 3.436 / 6.406 = 46.4% |

Median peak memory fell from 341 to 334 MiB on the laptop and from
278 to 277 MiB on Koelsch. On both machines, we reproduced the two
one-sided p-values, combined test, every lower limit and final random
number state for each seed.

The combined p-value was zero in the timed runs. In a separate
64-unit example we reproduced a nonzero combined p-value. In an
eight-unit example with ties, we enumerated all 56 assignments.
We reproduced the minimum p-value of 3/56 in the original row order
and 9/56 in reverse. CMRSS breaks ties in adjusted outcomes by row
order. We got the expected results for all 43 [new assertions](../dev/cmrss-benchmark/test-joint-observed.R)
and 218 earlier ones on each machine.

## Reusing the original order of treated outcomes

In three separate [laptop profiles](../dev/cmrss-benchmark/README.md),
R recorded 86 of 252 CPU samples in `sort_treat()`, about 34 percent.
CMRSS 0.2.25 already sorts the treated units by their original
outcomes before searching for the limits. It repeats that sort
inside the search because it omits the saved order when calling
`min_p_multiple_rank_sum()`.

When we passed the saved order for each labeling, we still recomputed
the adjusted ranks for every hypothesis. We [reduced median time](cmrss-treated-order.md)
by 36 percent on the laptop and 37 percent on Koelsch. We reproduced
the p-values and limits for all three seeds. All five changes remain
in the benchmark only.
