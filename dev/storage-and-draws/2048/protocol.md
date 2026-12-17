# Predictions at 2,049 units

We are testing [the estimate based on retries](../../../docs/sampler-hardware.md)
without using the timing results for 640, 660, 880 or 902 treated at
2,049 units to choose a method. We doubled each treated count from
the earlier study. We compare three methods in one stratum. We time
the same tasks, seeds and number of assignments as in the
[original experiment](../boundary/README.md).

## Before measuring the four other counts

We first time all five counts at 2,047 and 2,048 units. At 2,049
we initially time only 820 treated. For each task on each machine
we take the median elapsed seconds over seeds 901, 902 and 903 for
10,000 assignments. We use the 2,047 timings to see what happens
when we add a unit below the power of two. They play no part in
the prediction.

At 820 treated we subtract the 2,048 time from the 2,049 time for
the 1/2 start. We keep the sign of that difference. At each other
count we estimate the time at 2,049 by adding a multiple of that
difference to the time at 2,048 for the same count and method.

To compute the multiple, we divide the expected number of proposals
at 2,049 for that method and count by the expected number at 2,049
for the 1/2 start with 820 treated. We use the earlier
[binomial calculation](../range/analysis.R). We use zero for direct
selection. We choose the smallest predicted time. If predictions tie
we take the first method in the order direct, 3/8, 1/2.

We save all 24 predictions in a single file. Both machines verify
its SHA-256 digest and check all 24 entries before either can
measure the four other counts. Each phase requires a new directory.
The analysis script refuses to overwrite the predictions.

## How we score a prediction

For each of the 24 comparisons we divide the measured median time
for the chosen method by the fastest measured median time. A ratio
of one includes ties. We count differences below 1e-10 in this
ratio as ties to allow for how R stores elapsed seconds. We report
the number of fastest choices and the largest ratio. We compare
the predictions with the fixed 32% and 43% cutoffs and with keeping
the fastest method from 2,048. The three outputs for a given
machine and count share the same assignment draws.

The private library forces each method. We do not time automatic
selection or a complete test of a hypothesis. We exclude calibration
from the reported time for each method. A researcher who needs only
one run may spend longer calibrating than running the test.
