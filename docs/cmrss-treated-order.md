# Reusing the order of treated outcomes in CMRSS

I recommend including this R change in the CMRSS proposal. We cut
the median time for the combined test and all 500 lower confidence
limits by 36 percent on the laptop and 37 percent on Koelsch. We
reproduced the p-values and every limit for all three seeds.

## What we changed

CMRSS 0.2.25 already orders the treated units by their original
outcomes before searching for the limits. We passed that order
to each calculation of the minimum p-value. When CMRSS reversed
the treatment labels and negated the outcomes, we computed a new
order. We still ranked the adjusted outcomes for every hypothesis.

In the [tests](../dev/cmrss-benchmark/test-treated-order.R) we
enumerated all 56 ways to treat three of eight units. At a hypothesized
effect of 3, the treated outcome in row 7 ties the control outcome
in row 5. CMRSS assigns the later row the higher rank. At 3.01 the
treated outcome falls below the control outcome. We reproduced all
four Stephenson p-values at both effects.

## Time and memory

We used one synthetic experiment with 500 units. For each seed we
drew 10,000 assignments for each treatment labeling for the combined
test and again for the limits. Both versions used the same fastRI
sampler, joint C++ sums and C++ search.

| Seed | Laptop, sort again | Laptop, reuse | Koelsch, sort again | Koelsch, reuse |
| --- | ---: | ---: | ---: | ---: |
| 601 | 0.959 s | 0.625 s | 3.565 s | 2.190 s |
| 602 | 0.936 s | 0.603 s | 3.482 s | 2.170 s |
| 603 | 0.922 s | 0.597 s | 3.350 s | 2.210 s |

On the [laptop](../dev/cmrss-benchmark/treated-order-laptop.csv)
we saved 1 - 0.603 / 0.936 = 35.6 percent of the median time.
On [Koelsch](../dev/cmrss-benchmark/treated-order-koelsch.csv)
we saved 1 - 2.190 / 3.482 = 37.1 percent. Median peak memory fell
from 329 to 323 MiB on the laptop and stayed near 277 MiB on Koelsch.

For each seed, both versions reproduced the saved one-sided p-values,
combined test, all lower limits and final state of R's random number
generator byte for byte. The combined p-value was zero in all timed
runs. We also reproduced a nonzero p-value in the 64-unit test.
We got the expected results for 46 new assertions and 261 earlier
ones on each machine.

In three separate [laptop profiles](../dev/cmrss-benchmark/README.md),
R recorded 94 of 166 CPU samples in the function that computes
the adjusted ranks. We saw no samples in the original sorting
function. We verified the number of sorts directly in the tests.
We changed only private copies of the CMRSS functions.
