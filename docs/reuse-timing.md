# Reusing unit numbers in cpp_smaller

I recommend keeping the private change for further tests in large
strata with few treated units. We reproduced the same assignments.
We saved the most time when we computed the rank sum directly.

## How much time did we save?

We timed the whole upper-tail test on 10,000 assignments using
precomputed midranks. Each entry is the median number of
milliseconds across four seeds. We ran each method first twice.

| Treated | Laptop current | Laptop reuse | Koelsch current | Koelsch reuse |
|---|---:|---:|---:|---:|
| 2 of 57 | 0.364 | 0.351 | 2.423 | 2.288 |
| 10 of 100 | 1.892 | 1.845 | 7.852 | 7.761 |
| 90 of 100 | 3.356 | 3.522 | 11.051 | 11.143 |
| 4 of 820 | 1.068 | 0.732 | 5.499 | 3.803 |
| 820 of 2,049 | 128.435 | 127.530 | 516.706 | 527.311 |
| 1,229 of 2,049 | 129.842 | 132.983 | 503.812 | 535.419 |
| 2 of 10,000 | 8.287 | 0.953 | 25.425 | 4.642 |
| 10 of 10,000 | 9.025 | 3.074 | 31.664 | 11.825 |
| [Mixed](sparse-sampling.md) | 8.572 | 7.941 | 30.788 | 30.135 |

With two or ten treated among 10,000 we saved time for every seed
on both machines at both draw counts. With 1,229 treated among
2,049 we took longer with reuse for every seed at 10,000 draws.
Koelsch had other jobs running. Small differences may reflect
changes in machine load.

For 2 of 10,000 the rank test took $8.287/0.953 \approx 8.7$ times
as long on the laptop when we rebuilt the list. On Koelsch
the ratio was $25.425/4.642 \approx 5.5$. When we returned all the
labels the ratios were $37.95/33.73 \approx 1.13$ and $145.20/125.48 \approx 1.16$. We still have to write 10,000 labels per assignment
when a researcher requests them.

## Why expect different results for different designs?

In a single stratum with 10,000 units, the current sampler
writes 10,000 unit numbers before every assignment. It then
replaces one number for each unit selected.

With [reuse](reuse-units.md) we fill the list once per batch.
For each selection we replace one number and save its position.
After using the assignment we restore both slots. For two
selections we write $4(2) = 8$ numbers per assignment after
the initial fill.

For 820 selected out of 2,049 we instead write $4(820) = 3{,}280$
numbers after the initial fill. The current sampler writes
$2{,}049 + 820 = 2{,}869$. We do the same work on the list when
we select the 820 controls in a study with 1,229 treated.
We counted writes in the C++ source. We cannot predict elapsed
time from these counts alone.

## Which results stayed the same?

We checked $9(4)(1{,}000 + 10{,}000) = 396{,}000$ rank sums per
method per machine against replayed assignments. The ordered
assignments in the replays, ties, p-values and final R random
number states agreed across methods and machines.

The [measurements](../dev/reuse-units/summary.csv) include results
with 1,000 draws and peak process memory. In a laptop run returning
labels for 4 of 820, memory peaked at 195 MiB with reuse. In a
[repeat](../dev/reuse-units/README.md#laptop-memory-follow-up)
both methods peaked near 145 MiB for that design. We saw another
high peak with reuse at 1,229 of 2,049. R recorded equal allocation
totals inside the sampler. We cannot explain the higher peaks.

We [varied the treated count at five stratum sizes](reuse-switch.md).
