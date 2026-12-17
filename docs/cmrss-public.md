# Full CMRSS analysis with the public fastRI sampler

I recommend using `sample_rank_sums()` for the next CMRSS integration
trial. With the same draws, we used less memory than with assignment
matrices for every seed. To save more time I would next measure where
CMRSS spends time computing confidence limits. With direct sums we
spent less than one percent of each run building the null distributions.

## What we timed on Koelsch

We treated 250 of 500 units in the synthetic experiment from
`dev/cmrss-benchmark/analysis.R`. We tested whether the 475th smallest
effect (0.95 x 500 = 475) was at most zero. We computed all 500 lower
confidence limits at the 95 percent level.

For the test we drew 10,000 assignments with the original labels and
10,000 with the labels reversed. We repeated both draws for the limits.
That gave us 4 x 10,000 = 40,000 assignments per analysis. On each
assignment we used all four Stephenson scores with parameters
2, 6, 10 and 30.

We timed CMRSS 0.2.25 as installed and two alternatives using fastRI
0.0.0.9005 in private copies of the CMRSS functions. We rotated the
order across seeds. With matrices we multiplied
batches of 1,000 assignments by the scores in R. With direct sums we
added the scores in C++ while drawing each assignment.

| Seed | CMRSS seconds | Matrix seconds | Direct seconds |
| --- | ---: | ---: | ---: |
| 601 | 35.770 | 32.611 | 32.895 |
| 602 | 36.351 | 33.107 | 31.966 |
| 603 | 35.480 | 31.912 | 31.719 |
| Median | 35.770 | 32.611 | 31.966 |

With direct sums we took less time to build the four null distributions
for every seed. The median fell from 0.390 to 0.286 seconds. This
includes preparing the scores, drawing assignments, computing sums
and sorting them. For seed 602 we spent 0.284 / 31.966 = 0.89 percent
of the full analysis on those steps. For the full analysis we took
less time with matrices for seed 601.

Median peak memory for the R process was 309.9 MiB with CMRSS,
294.7 MiB with matrices and 277.5 MiB with direct sums. Each MiB
is 1,048,576 bytes.

## Which results agreed

The two fastRI methods used identical draws. For each seed we got
the same two one-sided p-values, combined p-value, 500 lower limits
and final random number state. We repeated the draws outside the
timed runs and verified that every rank sum agreed in draw order.

CMRSS uses a different sampler. With seed 602 we got a lower limit
of 0.57 for the 475th effect with CMRSS and 0.56 with both fastRI
methods. With different draws we may spend different amounts of time
finding the limits. We cannot attribute the full time difference
between CMRSS and fastRI to the sampler.

CMRSS reported a Monte Carlo p-value of zero in all nine runs.
That tells us little about agreement away from zero. In a separate
test with 24 of 64 units treated we verified a p-value strictly
between zero and one against CMRSS on the same assignments.
We also checked the balanced case with 32 treated. Across the four
standalone tests we got the expected results for all 64 assertions.

The scripts, reproduction instructions and `public-koelsch.csv`
are in `dev/cmrss-benchmark/`. We left both packages unchanged.
