# Faster combined Stephenson tests and confidence limits in CMRSS

I propose keeping the way CMRSS draws assignments and changing how
we compute the combined test and all the lower confidence limits.
We would keep the arguments to `cmrss()` unchanged.

I would start with completely randomized experiments and whole-number
Stephenson scores. In CMRSS 0.2.25 at commit `d9299ff` on
`whole-number-polynomial`, `cmrss()` defaults to polynomial scores.
These timings cover only Stephenson scores under complete randomization.

## What we measured

We used private copies of the CMRSS functions. We treated 250 of 500
units in one simulated experiment. We tested whether the 475th smallest
effect was at most zero and computed all 500 simultaneous 95% lower
confidence limits. We used `scores = "stephenson"` with
`s = c(2, 6, 10, 30)` and `nperm = 10000`. CMRSS drew 10,000
assignments for each treatment labeling for the test and again for
the limits.

| Median time over seeds 601, 602 and 603 | CMRSS 0.2.25 | With five changes |
| --- | ---: | ---: |
| Laptop | 9.393 seconds | 1.831 seconds |
| Koelsch | 35.922 seconds | 6.179 seconds |

For every seed on both machines we reproduced both one-sided p-values,
the combined test, all 500 limits and the final state of R's random
number generator. In every timed run CMRSS
estimated the combined p-value as zero.
In a separate 64-unit experiment we checked the treated units on every
draw. Both versions returned a combined p-value of 2 x 18/1,001 = 0.03596.

## What we would change

1. For each limit, evaluate the two endpoints once and pass those
   values to `uniroot()`.
2. Sort the original treated outcomes once for each treatment labeling.
3. Recompute the adjusted ranks for each hypothesis and use them for
   all four scores. Keep the current row order rule for tied outcomes.
4. Compute the four observed sums in one C++ call using the treated ranks.
5. Move the binary search over sorted null sums to C++. Include every
   sum equal to the observed sum in the upper tail.

The last two changes would introduce compiled code into CMRSS.
Both functions use the way RIQITE stores whole numbers. We would
need to test them against the existing R calculations whenever
that representation changes.

## A separate option for drawing assignments

In earlier runs with the five changes and `fastRI::sample_rank_sums()`,
the median times were 0.595 seconds on the laptop and 2.177 seconds
on Koelsch. With seed 602, CMRSS returned -3.92 for the lower limit
on the 37th smallest effect. With fastRI we drew different assignments
and got `-Inf`. I would offer fastRI only to users who request it.

Would you welcome a pull request for the five changes with the
current sampler and no dependency on fastRI?
