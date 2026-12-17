# Exact p-values with two probability arrays, December 16, 2026

We later [reduced the number of columns](../dev/array-layout/README.md#package-implementation-december-17-2026)
without changing when we use the map. The measurements below
describe the original arrays.

I recommend keeping 2 MiB as a provisional limit. We used the arrays
in all seven cases. In the rank test at $p=0.04348$ we cut the time
on the laptop from 4.625 to 0.427 milliseconds. For the same ranks
with only two assignments in the upper tail, the original method
was faster.

## Comparing fastRI with coin

We timed one inclusive upper-tail p-value per call. We report median
elapsed milliseconds per call across six batches. With coin we fit a new
test each time and obtain a reusable distribution. With fastRI we call
the unexported `.exact_linear_tail()` for one tail. For pairs we report
the faster of coin's two methods. We saved [both results](../dev/exact-coin/arrays/summary.csv).

| Design | Upper p | Laptop fastRI | Laptop coin | Koelsch fastRI | Koelsch coin |
|---|---:|---:|---:|---:|---:|
| Ranks 1 to 64, treat 17 to 48 | 0.50266 | 0.469 | 1.580 | 5.786 | 11.714 |
| Treat 21 to 52 | 0.04348 | 0.426 | 1.580 | 5.281 | 11.786 |
| Treat 32 plus 34 to 64 | 1.091e-18 | 0.021 | 1.625 | 0.250 | 11.857 |
| Two scores, 80 of 160 treated | 0.04084 | 0.027 | 1.519 | 0.225 | 11.000 |
| 80 pairs, equal gaps | 0.04646 | 0.093 | 6.357 | 0.701 | 50.250 |
| 80 pairs, gaps 1 through 4 | 0.05576 | 0.132 | 7.167 | 1.039 | 49.500 |
| 36 strata, treat 1/2, 1/4 or 2/3 | 0.04229 | 0.081 | 3.478 | 0.720 | 30.000 |

On Koelsch we saw a load average near 40 on 40 logical processors.
We also compared CPU time. On both machines fastRI was faster in
all seven cases by both measures. We did not time assignment sampling.

On both machines we reproduced all 54 [previous comparisons](exact-coin.md)
of upper and lower tails to the last printed digit. All 1,338 test
expectations passed on both. On the laptop we also checked 3,072
probabilities against [enumeration](interior-tails.md). The largest
absolute difference was below $5 \times 10^{-16}$.

## What the limit does

Following [Streitberg and Roehmel's algorithm in coin](codeberg.md),
we use one row per treated count and one column per sum. We read
probabilities from one array while writing to the other. For 32
treated out of 64 we use 33 rows and 1553 columns, from zero to
$33+34+\cdots+64=1552$. We reserved $2(33)(1553)(8)=819{,}984$ bytes
on the laptop. On Koelsch we use 16 bytes per probability, so the
two arrays took 1,639,968 bytes.

Before allocating either array, fastRI checks whether both fit in
2 MiB (2,097,152 bytes). Otherwise it stores only the unresolved
sums and treated counts in a map. We still enforce the separate
limit on how many such combinations we keep.

We measured the peak memory of each R process twice per case.
With both packages loaded we saw peaks of 231.7 to 236.8 MiB for
fastRI on the laptop and 221.8 to 222.7 MiB on Koelsch.
The array limit applies only to the two arrays.

## Comparing the two methods within fastRI

In a separate run we alternated the default with `max_array_bytes = 0`
to force the map. We used the same build for both. Times are in
milliseconds per call.

| Design | Laptop map | Laptop arrays | Koelsch map | Koelsch arrays |
|---|---:|---:|---:|---:|
| Ranks, p = 0.50266 | 5.156 | 0.469 | 24.500 | 5.786 |
| Ranks, p = 0.04348 | 4.625 | 0.427 | 22.375 | 5.333 |
| Ranks, p = 1.091e-18 | 0.0175 | 0.0210 | 0.164 | 0.266 |
| Two scores | 0.0260 | 0.0277 | 0.213 | 0.239 |
| Pairs, equal gaps | 0.229 | 0.094 | 1.411 | 0.737 |
| Pairs, unequal gaps | 0.519 | 0.133 | 3.077 | 1.038 |
| Mixed strata | 0.183 | 0.082 | 1.286 | 0.696 |

All three rank tests require the same array space. Yet for the very
small tail we save time with the map. Raising the limit alone cannot
resolve that difference. I recommend testing how many sums we still
need to track before we switch to arrays. We can then vary the limit
on larger studies using the [same timing procedure](../dev/exact-coin/README.md).

## Package check

We ran `devtools::check()` on the laptop with R 4.6.2. R reported
zero errors, warnings or notes for fastRI 0.0.0.9006. All 1,338
expectations passed without skips. R ran the examples and rebuilt
the vignette. We then [compared larger memory limits](storage-and-draws.md).
