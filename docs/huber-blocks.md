# Huber sums within blocks

I recommend testing the six riposte scores together with a separate
denominator for each block's Huber scores. With 5,000 units and
15-digit outcomes, I computed the Huber mid-p values more than four
times as fast this way on both machines. I found no consistent saving
in peak memory across machines at 10,000 draws.

## Exact ties

I added treated scores within each block. I then added pairs of
block totals as exact fractions. In a design with one treated unit
in each of four blocks of four, I checked all $4^4 = 256$ assignments
against direct multiplication by the treatment vectors. The C++ code
preserved a tie between two different assignments. It also preserved
a difference of about $2.7 \times 10^{-20}$ when I changed which
unit received treatment in each of the first two blocks.

With identical input files, I obtained identical signed sums,
two-sided mid-p values and final random number states across both
methods and machines in every paired run. The [tests](../dev/riposte-sums/test-huber-blocks.R)
also reproduced the minimum-p combination of six scores for three
batch sizes. I used the same seed for two calls to the sampler in
that test. I did not time the full riposte test.

## Time and peak memory

I treated 25 of 50 units in each of 100 blocks. Both methods used
the same C++ sampler, exact arithmetic and batches of 128 draws.
I started with the supplied Huber scores and timed through the
two-sided mid-p values. I measured peak resident memory for each
whole R process. These are medians of three runs with outcomes at
15 significant digits.

| Machine | Draws | Seconds, one denominator | Seconds, by block | Peak MiB, one denominator | Peak MiB, by block |
|---|---:|---:|---:|---:|---:|
| Laptop | 1,000 | 1.245 | 0.110 | 249 | 100 |
| Koelsch | 1,000 | 2.355 | 0.248 | 142 | 90 |
| Laptop | 10,000 | 2.198 | 0.465 | 268 | 187 |
| Koelsch | 10,000 | 4.238 | 0.965 | 152 | 154 |

I needed 113 columns to store each unit's score with one denominator.
With separate denominators I needed two. With outcomes recorded to
two decimal places I needed six columns versus one. In that study
the time for 10,000 draws fell from 0.295 to 0.212 seconds on the
laptop but rose from 0.503 to 0.513 seconds on Koelsch.

## 100,000 units

I ran only the block method once per machine and draw count, with
2,000 blocks and 15-digit outcomes. For the score columns alone I
used $200000 \times 8 / 2^{20} = 1.53$ MiB. I had [estimated](riposte-ties.md)
1.68 GiB for those columns with one denominator.

| Machine | Draws | Seconds | Peak MiB | Huber mid-p |
|---|---:|---:|---:|---:|
| Laptop | 1,000 | 3.45 | 301 | 0.4770 |
| Koelsch | 1,000 | 5.74 | 180 | 0.4770 |
| Laptop | 10,000 | 15.19 | 1,128 | 0.4830 |
| Koelsch | 10,000 | 26.84 | 722 | 0.4830 |

We still store the exact total for every draw to order the sums.
The [replication files](../dev/riposte-sums/README.md) include the
500-unit comparisons and the time spent on each step.

Before integrating this into riposte, I would test whether we can
save time and memory by computing all six scores on each draw in
one C++ call.
