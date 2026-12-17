# Which part of the quadratic calculation to speed up

For the 10,000 draws you often use, I would first test computing the
quadratic statistic in C++ from the six exact sums. I would keep the
current exact comparisons. At 1,000 draws, I would work first on
computing the null covariance.

We compute the covariance once from the scores and the design. We
then choose which sums to retain, invert their covariance matrix and
compute the weights for the quadratic. We reuse those weights for
every assignment. Increasing the number of draws adds work to the
last step, where we evaluate the quadratic for each assignment.

## Time for 5,000 units

I treated 25 of 50 units in each of 100 blocks. The table gives
median seconds over three seeds with outcomes recorded to 15
significant digits. The full test starts with the outcomes and ends
with the combined two-sided p-value. I report separate medians, so
the entries need not add to a median total.

| Machine | Draws | Covariance | Select sums, invert and compute weights | Evaluate quadratic | Full test |
|---|---:|---:|---:|---:|---:|
| Laptop | 1,000 | 0.635 | 0.069 | 0.146 | 1.597 |
| Laptop | 10,000 | 0.622 | 0.069 | 1.522 | 3.878 |
| Koelsch | 1,000 | 1.521 | 0.166 | 0.329 | 3.816 |
| Koelsch | 10,000 | 1.538 | 0.170 | 3.330 | 8.595 |

At 10,000 draws we spent about 39% of the full test on evaluation
on both machines. The final matrix inversion alone took 0.010
seconds on the laptop and 0.022 seconds on Koelsch.

With outcomes recorded to two decimal places, the same design gave
a different result at 10,000 draws. On Koelsch the covariance took
1.271 seconds and evaluation took 0.693. On the laptop the two took
0.568 and 0.555 seconds. I would keep both kinds of outcomes in the
next comparison.

## What to compare next

In all these runs we retained all six sums. For each assignment we
use six squared terms and $6 \times 5 / 2 = 15$ products of different
sums. R currently computes each of those 21 terms across all
assignments using GMP integers. I would test whether accumulating
those terms in C++ saves time for the full test. We can check every
exact quadratic value against the current calculation.

I repeated the [one-pass experiment](joint-riposte.md) at 500 and
5,000 units with timers inside the quadratic calculation. All 48 runs
reproduced the earlier results exactly. Laptop times varied between
runs. I would use the measurements to choose what to test next.
They do not establish how much time a rewrite would save.

The [profiling commands and raw timings](../dev/riposte-sums/profile-quadratic.md)
include both precisions and both study sizes.
