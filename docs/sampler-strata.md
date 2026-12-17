# Choosing a sampler within each stratum

I recommend adding a new sampler option with the same cutoffs for
all strata larger than 56. We would keep the existing samplers for
researchers who need to reproduce earlier draws. We have tested
the new option only in a private build.

We would use the smaller of the treated and control groups in
each stratum. Below 32% we would select its members one at a time.
From 32% through 43% we would [start at 3/8](three-eighths.md).
Above 43% we would start at 1/2. We would correct the initial
labels to preserve the exact treated count in each stratum.
We would keep the existing methods for pairs and other small strata.

## Does the speedup at 40% persist?

Yes. We timed one upper-tail test of a treated sum with 10,000
assignments. Entries are median milliseconds over three seeds with
40% treated in every stratum. We included ties and added the
observed assignment once. We used libcoin's individual-row method.

| Strata | Laptop current | Proposed | libcoin | Koelsch current | Proposed | libcoin |
|---|---:|---:|---:|---:|---:|---:|
| 16 of 60 | 69 | 42 | 53 | 155 | 89 | 108 |
| 10 of 100 | 92 | 40 | 51 | 181 | 96 | 112 |
| 2 of 500 | 66 | 31 | 44 | 153 | 69 | 107 |
| 2 of 1,000 | 132 | 60 | 85 | 305 | 133 | 217 |

The [figure](../dev/storage-and-draws/strata/strata.svg) shows
all 116 designs with equal stratum sizes and counts. We compare
times within rows because the total number of units differs.
In 92 designs the proposed rule changed the method relative to
`cpp_auto`. We finished sooner in 84 of those 92 on the laptop
and all 92 on Koelsch. All eight laptop losses occurred when
the smaller group contained 32% through one third of the units.
On the laptop repeat we finished sooner in 91 of 92. Only at
340 of 500 treated did we take longer on both runs.

## Mixed strata

We used [three designs](../dev/storage-and-draws/strata/README.md#designs).
The first included pairs and strata with up to 80% treated.
In the other two we combined a pair with two strata of each
size in the table above. We put the smaller groups either
inside the 32% to 43% interval or close to its endpoints.

| Design | Laptop current | Proposed | libcoin | Koelsch current | Proposed | libcoin |
|---|---:|---:|---:|---:|---:|---:|
| 140 strata | 561 | 463 | 518 | 1,155 | 979 | 1,140 |
| Inside the interval | 219 | 114 | 145 | 519 | 239 | 360 |
| Near the endpoints | 206 | 149 | 146 | 489 | 350 | 359 |

In all six comparisons the proposed option finished before
`cpp_auto` on every seed. Libcoin was faster on the laptop near
the endpoints. In the 116 designs with equal strata we beat libcoin
on median time in 76 on the laptop and 88 on Koelsch.

## Should the cutoffs vary with stratum size?

We timed each of the three methods separately on each machine.
For each of the [153 rules](../dev/storage-and-draws/strata/common.csv)
we divided the time for the method it selected by the fastest of
the three times in each design. With 32% and 43% we got the
smallest worst ratio over $2(116)=232$ comparisons. We selected
a method tied for first or faster than both alternatives in
219 of them.

Choosing separate cutoffs [for each size](../dev/storage-and-draws/strata/rules.csv)
would have changed our choices at 60 and 500 units. At 500 units,
for example, we would start at 3/8 from 33% through 42%.
With 340 of 500 treated we would save $55-49=6$ milliseconds on
the laptop but spend $130-120=10$ more on Koelsch. I would keep
one rule until we have evidence that separate cutoffs help across
machines.

Should we add this rule as a new option for both assignment
generators and `sample_rank_sums()`?
