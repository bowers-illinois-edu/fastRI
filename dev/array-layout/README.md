# Full and smaller arrays for exact permutation p-values

I would use the smaller layout when fastRI already uses arrays.
I would keep the map available when only the smaller arrays fit.
In that situation either method could be faster.

## When both layouts fit

We [used the same 55 cases](../rank-storage/README.md) drawn
from riposte, CMRSS and RIQITE. We timed one inclusive upper
tail from fixed scores in two R sessions on the laptop and two
on Koelsch. We counted a speedup when the slower method took
at least 1.10 times as long in all four sessions. We chose this
cutoff before timing to avoid counting small differences.

| Limit for two arrays | Both fit on both machines | Smaller consistently faster | Full consistently faster | Neither consistently faster |
|---|---:|---:|---:|---:|
| 2 MiB | 36 | 6 | 0 | 30 |
| 16 MiB | 46 | 13 | 0 | 33 |

For example, with RIQITE Stephenson scores at parameter 6 for
site S5 gains, both layouts fit under 2 MiB. In the first laptop
session we took 0.0264 ms with full arrays and 0.0222 ms with
smaller arrays. On Koelsch we took 0.363 and 0.241 ms.

We repeated the comparison with [common spacing removed](../../docs/exact-spacing.md)
inside each timed call. The same cases fit. With this extra work
we saw consistent gains for the smaller arrays in 3 of 36 cases
at 2 MiB and 10 of 46 at 16 MiB. We saw none for full arrays.

## Why the 2 MiB limit mattered

In the Electric Circuits study we fixed the number treated at each
of seven sites. With CMRSS Wilcoxon scores we observed a treated
sum of 3,979. Treating the highest ranks in each site would give
4,191. The full arrays had 4,192 columns for sums from 0 to 4,191.

We can instead store how far a partial sum falls below the best
sum for the same number treated so far. If the difference exceeds
4,191 - 3,979 = 212, even the best remaining choices cannot reach
the observed sum. A difference of 212 could still give a tie. We
kept 213 columns for differences from 0 through 212.

At most 36 teachers received treatment in any site. Each array
had 37 rows for counts from 0 through 36. On the laptop each
entry took 8 bytes. For two arrays the full layout needed
2 x 37 x 4,192 x 8 = 2,481,664 bytes. The smaller layout needed
2 x 37 x 213 x 8 = 126,096 bytes. On Koelsch each entry took
16 bytes. On both computers only the smaller arrays fit within
2 MiB. At 16 MiB we could compare the arrays directly.

At 2 MiB fastRI used the map for this calculation. With the
smaller arrays we took 1.83 ms instead of 19.22 ms in the first
laptop session. The speedups were 10.48x and 10.05x on the laptop
and 4.88x and 4.39x on Koelsch. At 16 MiB, comparing arrays
directly, the speedups were 1.08x and 1.04x on the laptop and
1.19x and 1.12x on Koelsch.

At site S5 the opposite happened for the pretest with CMRSS
polynomial scores at parameter 4. At 2 MiB fastRI used the map.
The smaller arrays took 2.32 and 2.36 times as long on the
laptop and 3.11 and 3.44 times as long on Koelsch. At 16 MiB
the smaller arrays beat the full arrays in all four sessions.

## What we would change

For the original scores at 2 MiB the smaller layout let us use
arrays in 50 cases instead of 38 on the laptop and 47 instead
of 36 on Koelsch. Across all 55 cases, including times when we
used the map, we found a consistent speedup in eight cases and
a consistent slowdown in one. The other 46 include cases where
the faster choice differed between computers. Other jobs were
running on Koelsch.

All reported p-values agreed with the independent reference
probabilities within 1e-11 relative error. We tested the smaller
layout in isolation. We left the package unchanged. See the
[reproduction commands](REPRODUCE.md) and [medians](medians.csv).

## Package implementation, December 17, 2026

We now use the smaller arrays only when the original full arrays
would fit. Where fastRI used the map, we keep it. The default limit remains
2 MiB. With diagnostics enabled, array_bytes gives the actual
allocation for both smaller arrays. That amount can be less than
the minimum budget that triggers array use.

For example, with ranks 1 through 64 and ranks 21 through 52
treated, we observed 1,168. The maximum is 1,552. We need
1,552 - 1,168 + 1 = 385 columns instead of 1,553. For two
arrays with 33 rows and 8 bytes per entry, the laptop allocated
2 x 33 x 385 x 8 = 203,280 bytes instead of 819,984.

With the revised package installed, we ran
`Rscript --vanilla dev/array-layout/verify-layout.R` from the
repository root on both computers. We reproduced the earlier
map choices and the reference probabilities for all 55 cases at
both limits. The program checks the allocated bytes against the
smaller layout in the original comparison. We also compared
3,072 p-values with enumeration on each computer using
[the enumeration script](../verify-exact-linear-tail.R).
The largest absolute difference was below 5e-16. All 2,099
package expectations passed on each computer.
