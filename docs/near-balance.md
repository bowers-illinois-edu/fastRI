# Why fastRI took longer at 49% and 51% treated

We [tested the method we use at 50%](unequal-sampler.md) with unequal
groups. In the public package at 50% fastRI drew up to 30 treatment labels at a time.
At 49% and 51% fastRI selected one unit at a time. We can keep
drawing 30 labels at once if we change when we stop adjusting
the number treated.

## Time for one upper-tail test

We timed 10,000 assignments of 10,000 units under complete
randomization. Each entry gives median seconds over seeds 901 to 906.

| Machine | Treated | fastRI cpp | fastRI cpp_smaller | libcoin |
| --- | ---: | ---: | ---: | ---: |
| Laptop | 49% | 1.0455 | 1.0245 | 0.4285 |
| Laptop | 50% | 0.1225 | 0.1265 | 0.4150 |
| Laptop | 51% | 1.0795 | 1.0475 | 0.4345 |
| Koelsch | 49% | 1.8520 | 1.8550 | 0.9890 |
| Koelsch | 50% | 0.3050 | 0.3050 | 0.9915 |
| Koelsch | 51% | 1.9395 | 1.8715 | 0.9930 |

At 49% the laptop took $1.0245 / 0.1265 = 8.1$ times as long
with `cpp_smaller` as at 50%. On Koelsch the ratio was
$1.8550 / 0.3050 = 6.1$. Both fastRI methods finished before
libcoin at 50% and after libcoin at 49% and 51%. We saw this
ordering for every seed on both machines with both 1,000 and
10,000 assignments.

We supplied the same integer scores from -2 to 2 each time.
We timed the observed treated sum, the draws, the simulated sums
and the upper-tail p-value. We included ties and added the observed
assignment once. For libcoin we included computing moments and
extracting simulated sums. We excluded ranking and returning
assignment matrices. We give both draw counts and peak memory
in the [results](../dev/smaller-group/near-balance/summary.csv).

## How we could treat 4,900 units

We would start with an independent fair coin toss for each unit,
as in our [existing C++ method](../src/fair_labels.h).
Suppose we get 5,000 treated units. We would draw a unit uniformly
from all 10,000. If treated, we would switch it to control.
Otherwise we would draw again. We would stop after 100 switches.
If we started below 4,900 we would switch controls to treatment.

Renumbering the units changes neither the probabilities of the
initial labels nor the chance of switching any eligible unit.
We can turn any set of 4,900 units into any other set of 4,900
by renumbering. So each final set has the same probability.

## When would we save work?

For 10,000 labels we need $\lceil 10000/30 \rceil = 334$ calls
to R's `R_unif_index()`. With 5,000 treated we expect to draw
$10000/5000 = 2$ units for the first switch. For the second we
expect $10000/4999$. We add these expectations until we reach
4,900 treated.

We [averaged over all possible starting counts](../dev/smaller-group/near-balance/expected.R)
using their binomial probabilities. At either 49% or 51% we
expect $334 + 203.2 = 537.2$ calls per assignment. Today
`cpp_smaller` uses 4,900. At 10% the same change would raise
the expected number of calls from 1,000 to about 16,424.

We need to time both methods on the same designs to find where
each is faster. We kept the current samplers and their seeded draws
unchanged while we compared them with a separate prototype.

We saved the [commands and checks](../dev/smaller-group/near-balance/README.md)
and the [sources of the sampling ideas](credits.md#drawing-a-random-sample-of-assignments).

## Tests for the proposed change

We checked the probabilities in R with five units. We have
$2^5 = 32$ initial labelings. Suppose we draw units uniformly with
replacement until we have drawn each unit at least once. We can
ignore repeat draws because no unit can switch twice. We have
$5! = 120$ equally likely orders of first appearance.
Each of the $32 \times 120 = 3840$ cases has the
same probability.

With two treated we have $\binom{5}{2} = 10$ possible treated sets.
With three treated we have the ten complements. In each design
we got each set in $3840/10 = 384$ cases. For $Y = 1,\ldots,5$
two pairs tie at six, $(1,5)$ and $(2,4)$. Four pairs exceed six.
The exact upper-tail p-value at six is therefore $(2+4)/10 = 0.6$.

The [tests](../dev/smaller-group/near-balance/test-unequal.R)
also cover mixed strata, ties at large scores and draws split
across batches.

We [timed the private sampler](unequal-sampler.md) on the laptop and
Koelsch.
We [compared six more allocations and tested the public option](auto-sampler.md).
