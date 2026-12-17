# Why the time changes at 40% treated

I recommend testing the 3/8 start in smaller strata when the
smaller arm contains 32% through 43% of the units.
We timed complete randomization of 10,000 units.
We left the public samplers unchanged.

## What happened at 40%

The treatment fraction stayed fixed. We changed how we chose the
4,000 treated units. Each method gives every set of 4,000 the same
probability. Only the 3/8 start beat libcoin on both machines at
40% treated.

| How we drew the assignment | Laptop seconds | Koelsch seconds |
|---|---:|---:|
| One unit at a time, as in the current cpp_auto | 0.818 | 3.002 |
| Start at 1/2 | 0.904 | 2.164 |
| Start at 3/8 | 0.321 | 1.100 |
| libcoin, individual rows | 0.408 | 2.041 |

We timed the upper-tail test for one treated sum with 10,000
assignments. We counted ties and added the observation once.
We report median seconds over seeds 901, 902 and 903. We repeated
the laptop run with the same draws. The time for 3/8 was 0.312
seconds on the repeat. The load average on Koelsch was near 40
on 40 logical processors. We compare methods within each machine.

With the current sampler we ask R to choose a unit 4,000 times.
With either of the other methods we can give 30 units independent
initial labels together. We then propose one unit at a time uniformly
from all 10,000. We switch the proposed unit only if doing so brings
us closer to 4,000 treated.

- At 1/2 we start with 5,000 treated on average. If we start with
  exactly 5,000, the first proposal has a 50% chance of removing
  a treated unit. By the last removal that chance is only 4,001/10,000.
- At 3/8 we start with 3,750 treated on average. If we start with
  exactly 3,750, the first proposal has a 62.5% chance of adding a
  treated unit. By the last addition the chance is still 6,001/10,000.

We need 334 groups of up to 30 units. At 1/2 we ask R for one
random integer per group. At 3/8 we need [three per group](three-eighths.md).
Averaging over all possible starts, we expect about 2,231 proposals
at 1/2 versus 408 at 3/8. At 40% the additional $2(334)=668$
initial calls save about $2231-408=1823$ proposals. A proposal
and a direct selection take different amounts of work, so we use
[measured times](../dev/storage-and-draws/range/summary.csv)
to choose between methods.

## Where to switch

![Seconds for the full test by the percentage in the smaller group](../dev/storage-and-draws/range/range.svg)

At 45% treated we need 4,500 units. Now the 1/2 start is closer
to the target than 3/8. Starting at 1/2 took 0.477 seconds on the
laptop versus 0.645 for 3/8. Libcoin took 0.409 seconds.

We [compared 153 rules](../dev/storage-and-draws/range/README.md#comparing-possible-cutoffs)
for using the same cutoffs on both machines. We tried percentages
from 30 through 45 in steps of one point with either arm smaller.
At each allocation we divided the time for the chosen method by the
time for the fastest fastRI method there. We chose the rule with
the smallest worst ratio.

For the 10,000-unit trials, I would select units directly at 30%
and 31%, start at 3/8 from 32% through 43% and start at 1/2
at 44% and 45%. For 61 of the 64 comparisons we would use the
fastest fastRI method. At 31% treated on Koelsch, direct selection
took 2.456 seconds versus 2.241 for 3/8. That was the largest
difference as a percentage of the faster time, $2.456/2.241-1 \approx 9.6\%$.
On the laptop the other two differences were at 44% and 56%
treated. On the repeat the order reversed at both fractions.

We compared the median for each proposed method with libcoin's
median. With 10,000 assignments we would have finished before
libcoin at 14 of 32 allocations on the laptop and 27 of 32 on
Koelsch. With 1,000 assignments the corresponding results were
9 of 32 and 27 of 32. These are comparisons of medians from the
three methods we timed. We then [tested the automatic choice](sampler-strata.md)
in a private build with smaller strata and mixed designs.
