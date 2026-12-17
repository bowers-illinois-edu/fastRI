# Where CMRSS spends time finding confidence limits

I recommend proposing [this patch](../dev/cmrss-benchmark/endpoints.patch)
to CMRSS. On Koelsch we cut the time for the full analysis by 22 to
23 percent in three runs. We got identical p-values and all 500 lower
limits for each seed.

## Elapsed seconds for the full analysis

For each limit, we evaluated the function at the two ends of the
search interval once. We reused those values for the next check
and passed them to R's `uniroot()` as `f.lower` and `f.upper`.
We recomputed them for the next limit because the hypothesis changed.
Both searches used fastRI's direct sums on the same four sets of
10,000 assignments.

| Seed | Original | Reuse | Seconds saved |
| --- | ---: | ---: | ---: |
| 601 | 32.493 | 25.212 | 7.281 |
| 602 | 31.614 | 24.697 | 6.917 |
| 603 | 31.124 | 23.869 | 7.255 |

For seed 602 we saved (31.614 - 24.697) / 31.614 = 21.9 percent.
We ran the revised search first for that seed and second for the
other two. Peak memory ranged from 277.6 to 278.5 MiB across the
six processes. We timed one synthetic experiment with four Stephenson
scores. The change is local to the CMRSS confidence limits.

We ran each search in a fresh process. Each of the six files agreed
byte for byte with the earlier direct-sum result for its seed. We
compared both one-sided p-values, the combined test, all lower limits
and the final random number state. CMRSS returned a combined p-value
of zero for this example. We also checked a nonzero p-value in a
64-unit test. The [individual timings](../dev/cmrss-benchmark/endpoints-koelsch.csv)
and [instructions](../dev/cmrss-benchmark/README.md) are in fastRI.

## How often CMRSS repeats the calculation

CMRSS 0.2.25 computes the test at the lower and upper ends of the
interval in `R/CMRSS_CRE.R` at lines 735 and 738. At line 741 it
computes both again to decide whether to search inside the interval.
The outcomes, candidate effect and simulated null distributions have
not changed. Each time it computes p-values for all four scores.

In our [500-unit example](cmrss-public.md), CMRSS loops from 500
down through 250 for each treatment labeling. It uses one extra
index per group before returning 250 limits. That gives
2 x (500 - 250 + 1) = 502 iterations. At two repeated evaluations
per iteration, CMRSS repeats 1,004 evaluations at line 741 alone.

## CPU seconds before the change

We used the same data and four sets of 10,000 assignments per seed
as in the earlier runs with `fastRI::sample_rank_sums()`. Every
0.01 seconds of CPU time, R recorded which functions were running.
For example, for seed 602 we saw the repeated evaluations in 397
of 3,303 samples, or 3.97 seconds out of 33.03 (12 percent).

| Work timed | Seed 601 | Seed 602 | Seed 603 |
| --- | ---: | ---: | ---: |
| Full analysis | 33.82 | 33.03 | 32.68 |
| Computing the limits, including their null distributions | 33.57 | 32.77 | 32.42 |
| Second check of both ends at line 741 | 4.05 | 3.97 | 3.95 |
| Evaluating both ends and the final answer in uniroot() | 5.92 | 5.80 | 5.70 |
| Evaluating candidates inside the search in uniroot() | 13.59 | 12.86 | 12.75 |

The last three rows are parts of the time spent computing the limits.
When CMRSS calls `uniroot()` at line 742, R evaluates both ends
again. R also evaluates the function at the answer it returns.
We cannot separate those three evaluations in this profile.
The elapsed times above measure the effect of both changes together.

## What else took time

For seed 602, we spent 15.60 seconds comparing whole-number rank sums
with the sorted null distributions and 13.14 seconds computing treated
ranks under candidate effects. These times include work during the
repeated checks.

After the change we profiled seed 602 again, outside the timed runs.
Of 2,494 CPU samples, we saw 1,202 in the comparisons and 968 in the
rank calculations. At 0.01 seconds per sample that gives 12.02 and
9.68 seconds out of 24.94. CMRSS computes the same treated ranks
for each of the four scores at a given candidate effect and index.
I would next test computing the ranks once for all four scores.

Before the change we ran the analysis twice for each seed, once recording function names
and once recording source lines as well. All six saved files matched
the originals byte for byte, including the p-values, all 500 limits
and the final random number state. We used the source lines for the
table. The [sample counts](../dev/cmrss-benchmark/profile-koelsch.csv)
and [commands](../dev/cmrss-benchmark/profile.md) are in fastRI.

## Tests for the revised search

In `dev/cmrss-benchmark/test-endpoints.R` we use all 20 ways to
treat three of six units. Only ranks 4, 5 and 6 sum to 15. Ranks
3, 5 and 6 sum to 14. At the 5 percent level we reject with a
p-value of 1/20 but do not reject with 2/20. We check the lower
limit in both row orders because CMRSS assigns the lower rank to
the earlier row when two adjusted outcomes tie.

With two scores and ten units, we check that each finite limit
is the first grid value we do not reject. We check all limits
together and a requested subset. We also count the evaluations at
each end, including a case where the lower limit is unbounded.

With the original function the tests detected that CMRSS supplied
neither endpoint value to `uniroot()`. With the patch we got the
expected results for all 44 new assertions and 64 earlier ones.
We changed only a temporary copy of the CMRSS function.
