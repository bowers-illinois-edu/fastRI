# Drawing small groups in large strata

I recommend testing whether we can reuse the list of unit numbers
in `cpp_smaller` before choosing a new default. That change could
preserve the assignments people already get with `set.seed()`.
Both private alternatives change them.

## The rank test

We held the statistic fixed at the sum of treated ranks. We timed
the whole upper-tail test with 10,000 assignments, including ties.
We computed the ranks before timing. We did not use riposte.

The entries are median milliseconds over seeds 901, 902 and 903.
With the current sampler we choose one unit at a time.
We [tested two alternatives](sparse-sampling.md). We can number
the possible subsets or choose several units from the same
random integer.

| Treated | Machine | Current | Subset numbers | Grouped choices |
|---|---|---:|---:|---:|
| 2 of 57 | Laptop | 0.373 | 0.346 | 0.299 |
| 2 of 57 | Koelsch | 2.482 | 1.958 | 2.183 |
| 10 of 100 | Laptop | 1.896 | 1.844 | 0.776 |
| 10 of 100 | Koelsch | 7.898 | 5.894 | 4.490 |
| 90 of 100 | Laptop | 4.392 | 3.640 | 1.500 |
| 90 of 100 | Koelsch | 11.000 | 11.228 | 7.971 |
| 4 of 820 | Laptop | 1.115 | 1.110 | 1.201 |
| 4 of 820 | Koelsch | 5.550 | 4.650 | 5.585 |
| 2 of 10,000 | Laptop | 8.280 | 0.697 | 8.080 |
| 2 of 10,000 | Koelsch | 25.265 | 3.940 | 23.964 |
| 10 of 10,000 | Laptop | 8.831 | 9.279 | 7.453 |
| 10 of 10,000 | Koelsch | 31.982 | 31.999 | 29.023 |
| Mixed | Laptop | 9.355 | 9.104 | 4.030 |
| Mixed | Koelsch | 30.916 | 29.634 | 19.299 |

In mixed strata we treated 1 of 2, 2 of 57, 10 of 100, 90 of 100,
0 of 4, 14 of 100 and 3 of 3. With 10 of 10,000 we could not
number every subset exactly in R. We used the current method
in that column. The time difference there gives one indication
of the variation we can get with the same draws. Koelsch had
other jobs running. I would give little weight to small differences
with three seeds.

## Why I would try reusing the list

For 2 of 10,000 I found the largest speedup when we computed the
rank test directly. We took $8.28/0.697 = 11.9$ times as long
on the laptop with the current method as with subset numbers.
On Koelsch the ratio was $25.265/3.940 = 6.4$.
When we returned every treatment label the same ratios were only
$39.31/33.08 = 1.19$ and $156.70/139.39 = 1.12$.

In [the current code](../src/assignment_batch.cpp) we write
10,000 unit numbers before choosing two. We repeat that step
for every assignment. With subset numbers we skip that work.
We also change how we select the two units, so these timings
cannot tell us how much time we saved on each change.

We could fill the list once per batch. Each time we choose a
unit we replace its number with the last available number.
We could record the positions we changed, then restore only
those positions before the next assignment. This could help
even when there are too many subsets to number.

## Grouping choices

For 10 of 100 and for mixed strata we saved time by grouping
choices on both machines at both draw counts.
For 4 of 820 we used three choices followed by one. On average
we need [5.16 calls to R's generator](../dev/sparse-sampling/README.md#why-grouping-can-require-more-draws)
instead of 5.00 for individual draws. Two pairs would take about
4.00 calls. We have yet to time that choice.

## What we verified

For each method and seed we reproduced the ordered assignments
in separate runs on both machines. We verified all
$7(3)(3)(1{,}000 + 10{,}000) = 693{,}000$ treated sums per machine
against those assignments. The machines agreed on every p-value
and tie count for the same method and seed.

The [results for both draw counts](../dev/sparse-sampling/summary.csv)
include peak memory. For the mixed rank test with 10,000 draws,
the median peak with the current and grouped methods was 84.5
and 85.1 MiB on the laptop. On Koelsch it was 78.3 and 78.2 MiB.
We measured the whole R process including startup and repetitions.
The [replication files](../dev/sparse-sampling/) include the
timing order, checks and sources for both methods.

Should we test whether restoring just the changed positions speeds
up `cpp_smaller` while preserving every assignment for a given seed?
