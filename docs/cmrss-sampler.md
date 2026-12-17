# CMRSS with its original draws

I recommend proposing the [five changes](cmrss-integration.md)
with CMRSS's current sampler first. We reproduced the results for
each seed on both machines. I would offer the faster fastRI sampler
as a separate option because users can get different confidence
limits with the same seed.

## Time for the combined test and all 500 lower confidence limits

We timed one completely randomized experiment with 250 of 500 units
treated. We tested whether the 475th smallest effect was at most
zero. We used Stephenson scores with parameters 2, 6, 10 and 30.
We drew 10,000 assignments for each treatment labeling for the test
and again for the limits, or 40,000 assignments in all.

We report median elapsed time and median peak memory over seeds
601, 602 and 603. Both versions used CMRSS 0.2.25 at `d9299ff`.

| Machine | Current CMRSS | With five changes | Speed ratio | Peak memory before and after |
| --- | ---: | ---: | ---: | ---: |
| [Laptop](../dev/cmrss-benchmark/cmrss-sampler-laptop.csv) | 9.393 s | 1.831 s | 9.393 / 1.831 = 5.1 | 363 to 361 MiB |
| [Koelsch](../dev/cmrss-benchmark/cmrss-sampler-koelsch.csv) | 35.922 s | 6.179 s | 35.922 / 6.179 = 5.8 | 307 to 313 MiB |

After the five changes, CMRSS spent most of the time preparing
scores, drawing assignments, summing scores and sorting the sums.
For seed 601 these steps took 1.340 / 1.827 = 73% of the time
on the laptop and 4.311 / 6.179 = 70% on Koelsch.

In the [earlier runs](cmrss-three-way.md) with the same five changes
and fastRI draws, the medians were 0.595 seconds on the laptop and
2.177 seconds on Koelsch. The time to find the limits can change
when we draw different assignments.

## What we reproduced

For each seed we reproduced both one-sided p-values, the combined
test, all 500 lower limits and the final state of R's random number
generator. With seed 602 we reproduced -3.92 for the 37th effect and
0.57 for the 475th. With fastRI draws we had obtained `-Inf` and 0.56.

The combined p-value was zero in every timed run. In a separate
[64-unit experiment](../dev/cmrss-benchmark/test-cmrss-sampler.R)
we checked the treated units on each of 4 x 1,001 = 4,004 draws.
Both versions gave one-sided p-values of 18/1,001 and 273/1,001.
The combined p-value was 2 x 18/1,001 = 0.03596.

We used private copies for the [comparison](../dev/cmrss-benchmark/cmrss-sampler.md).
We got the expected results for all 330 assertions on each machine.
We changed neither package.
