# When did using 15 bits save time?

I would try the [new conversion](integer-draws.md) only when we
can reduce the probability of rejection. We now have a private C++
implementation. I would keep the public samplers unchanged.

## Whole upper-tail tests

We used 10,000 assignments to test a treated sum with tied outcomes.
We kept the current cpp_rule cutoffs. At about 40% treated we started
by marking each unit with probability 3/8. At about 45% we used 1/2.
We corrected the number of marks by proposing one row at a time
from the full stratum. Here we can decide once per stratum whether
to change how we choose a row.

These are median milliseconds over three seeds. Each cell gives
the current time followed by the private version's time. We report
both elapsed time and the time the processor spent on the test
because the two times sometimes differed substantially on the laptop.

| Units | Treated | Laptop elapsed | Laptop CPU | Koelsch elapsed | Koelsch CPU |
|---:|---:|---:|---:|---:|---:|
| 2,048 | 922 | 173 to 115 | 104 to 102 | 218 to 220 | 218 to 220 |
| 2,049 | 820 | 151 to 96 | 108 to 81 | 247 to 225 | 247 to 225 |
| 2,304 | 1,037 | 228 to 138 | 171 to 124 | 312 to 258 | 313 to 257 |
| 10,923 | 4,915 | 1,115 to 1,137 | 744 to 796 | 1,340 to 1,543 | 1,340 to 1,539 |

At 2,048 we kept R's method. The large difference in laptop elapsed
time there gives us a reason to repeat close comparisons.
At 2,049 rows we reduced the rejection probability from
$2,047/4,096$ to $2,033/32,768$. At 10,923 rows we gained nothing
because $5,461/16,384=10,922/32,768$.

At 40% and 45% treated we reduced the rejection probability at
2,049, 2,304 and 3,072 rows. In all $3(2)=6$ cases on each computer
we used less processor time. We identified this pattern after
seeing the results. Three seeds per design give us little information
about the variability in times.

At 25% treated we selected rows directly. We had one fewer row
available after each selection. With 10,923 units we saved processor
time on both computers. After just one selection we had 10,922
choices, so we could give each row three inputs instead of two. We measured 1,012 versus 685 milliseconds on the laptop
and 2,456 versus 2,126 on Koelsch. We would need to time any rule
that adds work at every selection.

## Reproducibility

Both machines passed 87 [test expectations](../dev/storage-and-draws/integers/test-integers.R).
For each build we reproduced the ordered sums and final R random
states across machines in all $22(3)=66$ tests. We reproduced
the counts including ties. For one run the two computers printed
$9,596/10,001$ as 0.959504049595040 and 0.959504049595041.
The two builds can produce different assignments for the same seed.

See the [scripts and timings](../dev/storage-and-draws/integers/README.md)
for all designs, including the mixed strata.

Should we test switching only when we can reduce rejections,
starting with corrections of initial marks?
