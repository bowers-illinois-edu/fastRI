# Common spacing and exact tails

I recommend reducing the spacing of whole-number scores before
we allocate arrays for an exact tail. We should still use the map
when we need only a few sums near the largest possible outcome.

## Why the p-value stays the same

Suppose the scores in one stratum differ in steps of 6 and in
another in steps of 10. Within each stratum we can subtract
the same constant from all scores. We can choose a different
constant for each stratum. Because we fix the treated
count in each stratum, we subtract the same total from the
observed sum and every possible treated sum.

Now we can divide all the differences by 2, the greatest common
divisor of 6 and 10. Every comparison and tie stays the same.
Dividing the first set by 6 and the second by 10 would change
how much weight each stratum gets.

We used the score closest to zero in each stratum as its constant.
The distance from a score to that constant is at most twice the
magnitude of the score. When we divide by at least 2, no score
increases in magnitude. We used 64-bit integers in C++ to subtract
because R can round the difference between two large integers.

## When smaller tables saved time

We treated 32 of 64 people and used scores equal to 1 plus
32 times rank. After reducing the spacing we used 0 through 63.
The largest possible treated sum is then 32 + ... + 63 = 1,520.
Including zero we need 1,521 columns for each of 33 possible
counts from 0 through 32. For the two arrays we used
2 x 33 x 1,521 x 8 = 803,088 bytes on the laptop. On Koelsch
each entry took 16 bytes, so we used 1,606,176 bytes. Both fit
under 2 MiB. With the original scores we used a map to store
only the sums still needed.

We report median milliseconds for the inclusive upper tail over
[six repetitions](../dev/exact-spacing/README.md). We checked the
p-values with R's Wilcoxon distribution.

| Observed ranks | p-value | Laptop map | Laptop reduced | Koelsch map | Koelsch reduced |
|---|---:|---:|---:|---:|---:|
| 21 through 52 | 0.043478 | 4.749 | 0.497 | 11.790 | 2.681 |
| 32 and 34 through 64 | 1.09e-18 | 0.019 | 0.036 | 0.081 | 0.213 |

Near 0.05 the time ratios were 4.749/0.497 = 9.6 on the laptop
and 11.790/2.681 = 4.4 on Koelsch. For the second row only two
assignments reached the observed sum. There we spent more time
on the arrays and the extra checks than on the original map.

Should we test starting with the map and switching to the reduced
arrays only after enough partial sums accumulate?
