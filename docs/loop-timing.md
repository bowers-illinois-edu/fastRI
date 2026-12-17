# Does choosing a correction loop in advance save time?

I would keep the public sampler unchanged. Separate loops usually
saved a few milliseconds on Koelsch. I found no consistent gain
on the laptop. I would keep the simpler single loop for the next
private comparison.

## What we changed

When we need to adjust the number of initially treated units,
we propose one row at a time. We can ask R for a row number or
[use 15 random bits](integer-draws.md) to choose it ourselves.
We use R's generator in both cases.

In the [earlier prototype](correction-timing.md) we decided which
method to use once per stratum per batch. But we checked that
decision for every proposal. We moved the check outside the loop.
We verified in the compiled code on both machines that we removed
the repeated check.

## How often the separate loops were faster

We timed whole tests with 10,000 assignments. At each of ten
sizes we treated about 40% or 45%. We compared median elapsed
milliseconds across three seeds. For each design we subtracted
the separate-loop time from the single-loop time. The last
column gives the median of those differences.

| Computer | Row method | Faster | Tied | Slower | Median ms saved |
|---|---|---:|---:|---:|---:|
| Koelsch | R | 8 | 1 | 1 | 2.5 |
| Koelsch | 15 bits | 7 | 1 | 2 | 4 |
| Laptop | R | 4 | 1 | 5 | -1.5 |
| Laptop | 15 bits | 5 | 0 | 5 | -2 |

For 4,915 treated out of 10,923 we used R. On Koelsch the single
loop took 1,387 milliseconds. Separate loops took 1,371, saving
16. On the laptop the single loop took 520 milliseconds. Separate
loops took 588, adding 68.

Did we remove the slowdown relative to the current package?
On Koelsch, when we kept R's method, the separate loops still
took longer than the current package in eight of ten comparisons.
The median difference was two milliseconds. We cannot attribute
such small differences to a single instruction after three runs.

We also timed one design with direct selection and one with
mixed strata. Across all 22 designs we reproduced the ordered
sums, ties and final R random states between the two private
builds at each seed. We matched those results across machines.
See the [code and results](../dev/storage-and-draws/loops/README.md).

Should we retain the single loop for further private comparisons?

