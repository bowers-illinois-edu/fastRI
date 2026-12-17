# Using fastRI to compute six riposte sums

I recommend trying `sample_rank_sums()` in riposte's unadjusted
two-sided minimum-p test. In the larger study we reduced median
peak memory from 506 to 186 MiB on the laptop and from 343 to
154 MiB on Koelsch. The time saved for the whole test depended
on the computer.

## What we compared

We used riposte 0.0.0.9018 to compute the six scores and split
their exact numerators into pieces. In both versions we drew
the same assignments with fastRI's `cpp_smaller`. In one we
returned the treatment labels to riposte for matrix multiplication.
In the other we passed the pieces to fastRI to sum during sampling.
We used riposte to put the sums back together and compute the
quadratic statistic and combined p-value.

These [timings](../dev/riposte-fixed/README.md) compare ways to
compute the sums. We did not compare the assignment generators
in the two packages.

## Time in seconds for 10,000 draws

We report medians over four seeds. The full calculation starts
with recorded outcomes and ends with the combined p-value.
For the larger study we treated 25 of 50 people in each of
100 blocks. The other studies each had 500 people.

| Machine | Design | Sums via labels | Direct sums | Full via labels | Full direct |
|---|---|---:|---:|---:|---:|
| Laptop | Complete | 0.116 | 0.069 | 0.801 | 0.760 |
| Laptop | Mixed | 0.128 | 0.070 | 0.849 | 0.798 |
| Laptop | 100 blocks | 1.094 | 0.393 | 2.533 | 1.822 |
| Koelsch | Complete | 0.209 | 0.151 | 1.679 | 1.629 |
| Koelsch | Mixed | 0.215 | 0.153 | 1.789 | 1.725 |
| Koelsch | 100 blocks | 1.135 | 0.957 | 4.611 | 4.430 |

For the larger study the full time fell by 1 - 1.822/2.533 = 28%
on the laptop and 1 - 4.430/4.611 = 4% on Koelsch. We spent less
time with direct sums on each of the four seeds on both computers.
We used outcomes recorded to two decimal places. With more digits
we may need more pieces per score.

## What we verified

For each method on each computer we checked
3 x 4 x (1,001 + 10,001) = 132,024 rows including the observed
assignments. We matched every signed sum, quadratic value,
component p-value and combined p-value. We also matched the final
state of R's random number generator.

Both methods used riposte's original Huber scores. We tested
a [row-order correction](riposte-median.md) separately.

Should we send the comparison and the median correction to
the colleague working on riposte?
