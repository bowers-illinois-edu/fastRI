# Exact storage and assignment sampling, December 16, 2026

I recommend testing a new C++ sampler at 40% and 60% treated.
At those fractions libcoin still computed the treated-sum test
faster on both machines. We can keep working on exact tests
separately. I would try 16 MiB together with a rule for when to
switch from a map to arrays. I left the 2 MiB default unchanged.

## When extra space helps

With 64 of 128 treated, we computed exact upper tails for the
treated rank sum. We checked [six limits from 0 to 64 MiB](../dev/storage-and-draws/README.md)
against R's Wilcoxon probabilities. We timed the two methods directly.
We report median milliseconds per call over six batches.

With a map we store only the combinations of partial sum and number
treated for which we still need to decide whether the final sum
reaches the observed value. With arrays we reserve space for all
combinations. Each of two arrays has 65 rows for 0 through 64 treated.
We need 6,177 columns because ranks 65 through 128 sum to 6,176.
At 8 bytes per cell on the laptop we need $2(65)(6177)(8)$ bytes
or 6.13 MiB. At 16 bytes on Koelsch we need 12.25 MiB.
The arrays fit at 8 MiB only on the laptop. At 16 MiB they fit on both.

| Observation | Peak combinations | Laptop map / arrays | Koelsch map / arrays |
|---|---:|---:|---:|
| 1 below maximum | 1 | 0.021 / 0.047 | 0.165 / 7.000 |
| 16 below | 38 | 0.034 / 0.056 | 0.272 / 7.06 |
| 32 below | 110 | 0.090 / 0.080 | 0.746 / 7.429 |
| 128 below | 785 | 1.880 / 0.373 | 10.600 / 10.800 |
| 256 below | 1,982 | 7.357 / 0.879 | 34.500 / 17.333 |
| $p=0.049888$ | 13,810 | 96.000 / 7.06 | 407.000 / 88.000 |

On the laptop we first saw faster array times at 32 below the
maximum among [the sums we tried](../dev/storage-and-draws/storage-summary.csv).
On Koelsch we saw nearly equal times at 128 below. At 256 below
the arrays took about half as long as the map.

The spacing of scores matters too. In the [64-unit trial](exact-arrays.md)
at $p=0.04348$, multiplying all scores by 32 left the same 1,660
combinations to track. On Koelsch the arrays then took 48.0 milliseconds
versus 21.3 for the map. Before scaling, we took 5.4 milliseconds
with arrays versus 21.5 with the map.
I would first divide out common integer factors where possible.
Then I would test starting with the map and switching only if enough
sums accumulate. We measured the peak after the fact. We do not
know it at the start of a test.

## Returning labels and computing a p-value

We drew 10,000 assignments of 10,000 units. For returning labels
alone, fastRI's `cpp_auto` took less time than fastRI's R sampler in
[all nine designs](../dev/storage-and-draws/draws-summary.csv) on both machines.

For the full treated-sum test we compared `cpp_auto` with libcoin's
individual-row method. We counted ties in the upper tail and added
the observation once. We report median seconds across three seeds.

| Treated | Laptop fastRI | Laptop libcoin | Koelsch fastRI | Koelsch libcoin |
|---|---:|---:|---:|---:|
| 1% | 0.031 | 0.409 | 0.103 | 2.054 |
| 10% | 0.286 | 0.408 | 0.885 | 2.147 |
| 40% | 0.822 | 0.414 | 3.070 | 2.072 |
| 48% | 0.239 | 0.409 | 0.802 | 2.105 |
| 50% | 0.118 | 0.411 | 0.550 | 2.054 |
| 52% | 0.243 | 0.410 | 0.817 | 2.096 |
| 60% | 0.841 | 0.409 | 2.720 | 2.120 |
| 90% | 0.369 | 0.418 | 1.106 | 2.095 |
| Mixed strata | 0.565 | 0.515 | 1.807 | 1.926 |

At 48% treated, selecting members of the smaller group one at a time
took 0.998 seconds to return labels on the laptop. With `cpp_auto`
we started with independent fair labels and corrected the count.
We took 0.226 seconds. At 40% we still select 4,000 units one at a time.

At 40% on the laptop, returning sums alone took 0.825 seconds.
The full test took 0.822. On Koelsch the times were 2.990 and
3.070. We ran the sums separately, so I would not interpret small
differences. We saw a load average near 40 on 40 logical processors
on Koelsch. We reproduced the ordered sums and final random states
across machines. We saved [both draw counts and memory measurements](../dev/storage-and-draws/README.md).

## A candidate for 40% and 60%

We could start closer to 40%. For each unit we would toss three
independent fair coins. We would mark that unit if the first toss
came up heads and at least one other toss came up heads. Three of
eight outcomes qualify. We can do this for 30 units at once with
three random integers. At 60% treated we would mark controls instead.

We would then [correct the count](near-balance.md) by switching
uniformly chosen eligible units. We give every unit the same chance
of an initial mark. We also treat every eligible unit alike during
correction. Renumbering the units therefore leaves the probability
of each final subset unchanged. We can turn any subset of the target
size into any other by renumbering.

With five units we [enumerated all starts and visit orders](../dev/storage-and-draws/test-three-bits.R).
Each of the ten possible pairs had probability 1/10. The same held
for triples. Using the [expected number of corrections](../dev/storage-and-draws/README.md#a-candidate-for-40-and-60-treated),
with 10,000 units we would expect about
$3(334)+408=1410$ calls to R's uniform integer generator per
assignment including corrections. The current method uses 4,000.
Calls take different amounts of time depending on the range of
integers requested. We then [tested and timed the C++ prototype](three-eighths.md)
on both machines.
