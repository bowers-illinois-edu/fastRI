# Computing treated ranks once for four scores

I recommend proposing the [shared ranks patch](../dev/cmrss-benchmark/shared-ranks.patch)
to CMRSS along with the [endpoint patch](cmrss-profile.md). With the
endpoint change already in place, we cut the time for the full analysis
by another 30 to 34 percent. We got the same p-values and all 500 lower
confidence limits for each seed.

## Elapsed seconds on Koelsch

We repeated the [500-unit experiment](cmrss-public.md) in fresh R
processes. Both versions used fastRI's direct sums on the same four
sets of 10,000 assignments per seed. We timed the combined test and
all the limits together. We ran the revised version first for seed
602 and second for the other two seeds.

| Seed | Separate rankings | Shared ranks | Seconds saved |
| --- | ---: | ---: | ---: |
| 601 | 25.685 | 16.992 | 8.693 |
| 602 | 24.363 | 17.008 | 7.355 |
| 603 | 24.062 | 16.026 | 8.036 |

For seed 602 we saved 7.355 / 24.363 = 30.2 percent. Median peak
memory fell from 278.3 to 270.7 MiB. These [measurements](../dev/cmrss-benchmark/shared-ranks-koelsch.csv)
cover one synthetic data set with four Stephenson scores.

For each effect index and candidate effect, CMRSS now computes the
treated ranks once in the private copy. We also build the indicator
of treated ranks only once and skip two function calls per score.
The timings include all three changes. Each score keeps its own
null distribution and tie comparisons. The patch applies only to
multiple scores with whole-number null statistics. Numeric, polynomial
and mixed inputs retain the original calculation.

## What the tests check

In `dev/cmrss-benchmark/test-shared-ranks.R` we use all 56 ways to
treat three of eight units. We compute the four p-values separately
by enumeration. We check each one because an error in a larger
p-value could leave the smallest unchanged. We vary the candidate
effect, the effect index and the order of rows with tied adjusted
outcomes.

We also check what happens when a caller supplies null statistics.
For treated ranks 5, 8 and 1, we get a rank sum of 14 and a sum of
squared ranks of 90. Of the 56 assignments, 28 give a rank sum of
at least 14 and 19 give a sum of squares of at least 90. The smaller
p-value must be 19/56 whichever score comes first. For treated ranks
4, 5 and 6 the ordinary rank sum gives the smaller p-value, 22/56
versus 28/56. Testing both cases catches either score being omitted.

In the full 64-unit example we count the calls for both treatment
labelings. Each evaluation must use one ranking and four tail
calculations. We compare both one-sided p-values, the combined
p-value, every lower limit and the final random number state with
the version that already reuses endpoint values.

All 50 new assertions and 108 earlier ones gave the expected answers.
The original function ranked four times in each of the six small
examples. With the patch we observed one ranking per hypothesis.
Each of the six timed runs reproduced the earlier direct-sum file
byte for byte. The combined p-value was zero in the timed example
and strictly between zero and one in the 64-unit test.

## Where the time went for seed 602

We profiled a separate run after timing. R recorded 1,685 samples
at 0.01 CPU seconds each. We spent 2.58 seconds on treated ranks
(258 samples), down from 9.68 in the [previous profile](cmrss-profile.md).
We spent 11.38 of 16.85 seconds comparing observed sums with the
sorted null distributions (1,138 samples). Of those 11.38 seconds,
10.71 were in `RIQITE::whole_compare()` (1,071 samples).

I would next test whether we can shorten the search through the
sorted sums while preserving the exact treatment of ties. The
[replication commands](../dev/cmrss-benchmark/README.md) use private
copies of both CMRSS functions. Neither installed package changed.
