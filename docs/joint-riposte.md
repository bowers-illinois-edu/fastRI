# One draw for all six riposte scores

I recommend keeping the C++ version that computes all six sums in
one pass. It draws treatment once for all six scores. We can then
compute the quadratic statistic for riposte's default two-sided
minimum-p test from those same sums.

I would next resolve a problem in the December 14 draft of riposte.
In an extreme example I changed the combined p-value by changing
the row order. I give the example below. I kept the comparison in
fastRI's `dev/riposte-sums/` and left both packages unchanged.

## What changed with one pass

In the earlier version I drew assignments for five scores and then
replayed those assignments for Huber. I compared the two versions on
the same recorded outcomes with the same seed. I treated 25 units
in each block of 50. I ran three seeds at each combination of 500
or 5,000 units, 1,000 or 10,000 draws and two recording precisions.
That gave me $3 \times 2 \times 2 \times 2 = 24$ pairs of runs per machine.

I got identical signed sums, quadratic values and p-values on every
paired run. I also reproduced them across machines. I spent less
time drawing and summing in 40 of 48 pairs with one pass. I spent
less time on the full test in 30 of 48 pairs. The largest difference
in median peak memory was 3.23 MiB.

These are median seconds at 5,000 units and 10,000 draws. I timed
the full calculation from recorded outcomes through the combined
p-value. Both versions use the same exact arithmetic. I did not
compare with the installed riposte package.

| Machine | Recorded outcomes | Draws and sums, two passes | Draws and sums, one pass | Full test, two passes | Full test, one pass |
|---|---|---:|---:|---:|---:|
| Laptop | 15 significant digits | 0.558 | 0.337 | 4.788 | 4.043 |
| Koelsch | 15 significant digits | 1.013 | 0.806 | 8.729 | 8.548 |
| Laptop | 2 decimal places | 0.346 | 0.278 | 2.105 | 2.116 |
| Koelsch | 2 decimal places | 0.664 | 0.477 | 4.395 | 4.173 |

With 15 significant digits, I spent 5.04 of 8.55 seconds on Koelsch
computing the null covariance and the quadratic statistic. I would
time those two steps separately before trying to speed up sampling
again.

Laptop timings varied more. At 5,000 units and 1,000 draws with
15 significant digits, median time rose from 1.78 to 2.70 seconds.
The drawing and summing step took about 0.05 seconds either way.
With three runs per setting I would avoid attributing the whole
difference to the sampler.

## When changing the row order changes a tie

I used two blocks with the same outcomes $(1, 2, M, M, 3M)$, where
$M = 10^{18}$. I treated the unit with outcome 1 in the first block
and the unit with outcome 2 in the second. I used all $5 \times 5 =
25$ assignments. I kept each person's treatment with that person
when I changed the row order.

The absolute deviations from the median in increasing order are
$0, 0, M-2, M-1, 2M$. For the Huber scale we need the middle value,
$M-2$. The draft converts the deviations to R numbers for sorting.
R then stores $M-2$ and $M-1$ as the same number. With 1 before 2
the draft used $M-1$. With 2 before 1 it used $M-2$.

With 2 before 1 in both blocks I obtained the correct Huber scores
and a combined p-value of $11/25 = 0.44$. Reversing those two rows
in one block gave $10/25 = 0.40$. I found no such rounding of
distinct deviations to the same number in the benchmark inputs.

The [replication files](../dev/riposte-sums/README.md) include
[the row-order example](../dev/riposte-sums/check-joint-order.R)
and the timings for both machines. Before integration I recommend
ordering absolute deviations as fractions when R would tie two
different values.
