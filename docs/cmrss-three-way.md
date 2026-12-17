# CMRSS with and without fastRI

I recommend proposing the five changes to CMRSS separately from
the option to use fastRI. With the fastRI draws held fixed, we cut
the median time for the combined test and all 500 lower confidence
limits by about 93 percent on both machines. Switching samplers
saved time too, but changed some confidence limits for the same seed.
We later [timed the five changes with CMRSS's own sampler](cmrss-sampler.md).

## Full analysis

We used one synthetic experiment with 250 of 500 units treated.
We tested whether the 475th smallest effect was at most zero.
We used Stephenson parameters 2, 6, 10 and 30. For each seed
we drew 10,000 assignments for each treatment labeling for the test
and again for the limits, or 40,000 assignments per analysis.

We timed CMRSS 0.2.25 at commit `d9299ff` and two versions
using `fastRI::sample_rank_sums()`.
In the first we changed only how CMRSS builds the null distributions.
In the second we also applied the [five proposed changes](cmrss-integration.md)
to how CMRSS computes the test and limits.

| Version | Laptop seconds | Koelsch seconds | Laptop peak MiB | Koelsch peak MiB |
| --- | ---: | ---: | ---: | ---: |
| CMRSS | 9.450 | 35.593 | 365 | 310 |
| CMRSS with fastRI | 8.139 | 32.002 | 332 | 279 |
| CMRSS with fastRI and all five changes | 0.595 | 2.177 | 329 | 277 |

We report medians over three seeds. On the laptop we ran the full
analysis 9.450 / 0.595 = 15.9 times as fast with all the changes.
On Koelsch we ran it 35.593 / 2.177 = 16.3 times as fast.

## Where we saved time

We timed the four calls that build the null distributions separately.
On the laptop, median time fell from 1.245 to 0.111 seconds.
On Koelsch it fell from 4.083 to 0.291 seconds. These times include
preparing scores, drawing assignments, adding scores and sorting
sums. They exclude the search for confidence limits.

With the same fastRI draws, we saved 8.139 - 0.595 = 7.544 seconds
on the laptop by making the five changes to CMRSS. On Koelsch we
saved 32.002 - 2.177 = 29.825 seconds. For every seed the
two fastRI versions gave identical one-sided p-values, combined
tests, lower limits and final states of R's random number generator.

## Why I would keep the choice of sampler explicit

CMRSS and fastRI draw different assignments for the same seed.
The number of steps needed to find a limit can then differ too.
We cannot attribute the full time difference between the first two
rows to drawing assignments.

With seed 602, the lower limit for the 475th effect was 0.57
using CMRSS and 0.56 using fastRI. We saw the largest difference
for the 37th effect. CMRSS returned -3.92 for the lower limit.
With fastRI the lower limit was `-Inf`. All three
versions returned a combined p-value of zero in every timed run.
In a [separate 64-unit test](../dev/cmrss-benchmark/test-treated-order.R)
we verified that the two fastRI versions agreed at a nonzero p-value.

The [commands](../dev/cmrss-benchmark/three-way.md) and individual
measurements for the [laptop](../dev/cmrss-benchmark/three-way-laptop.csv)
and [Koelsch](../dev/cmrss-benchmark/three-way-koelsch.csv) are
in `dev/cmrss-benchmark/`.
