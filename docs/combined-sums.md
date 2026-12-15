# Computing several rank sums on the same draws

In riposte I used the same two rank sums for five combined tests.
On the laptop I got the minimum-p result in 2.11 seconds with direct
sums and 4.40 seconds with assignment matrices at 10,000 draws.
The other four combinations took almost the same time because most
of the work went into drawing assignments and computing the two sums.

Both calculations used fastRI's C++ sampler. With matrices I computed
all sums in R with one `crossprod()` per batch. With direct sums I
added each treated unit's scores in C++ as I drew the assignment.
In both cases I used the same downstream code to compute the p-values.

## Time through the p-value and peak memory

I report medians over three seeds. For riposte the table gives the time
for the two-sided minimum-p test including the quadratic statistic.
I measured peak memory for the entire R process. In riposte that
includes all five combinations. Each MiB is 1,048,576 bytes.

| Study | Machine | Draws | Matrix seconds | Direct seconds | Matrix MiB | Direct MiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| CMRSS | Laptop | 1,000 | 0.0171 | 0.0130 | 260 | 255 |
| CMRSS | Laptop | 10,000 | 0.0751 | 0.0351 | 302 | 268 |
| CMRSS | Koelsch | 1,000 | 0.0429 | 0.0425 | 238 | 234 |
| CMRSS | Koelsch | 10,000 | 0.1170 | 0.0986 | 263 | 253 |
| riposte | Laptop | 1,000 | 0.522 | 0.298 | 180 | 130 |
| riposte | Laptop | 10,000 | 4.401 | 2.113 | 198 | 145 |
| riposte | Koelsch | 1,000 | 1.315 | 0.857 | 148 | 119 |
| riposte | Koelsch | 10,000 | 9.957 | 5.393 | 156 | 128 |

In CMRSS I treated 250 of 500 units. I combined Stephenson scores
with $s = 2, 6, 10, 30$ to test whether the largest individual effect
was at most zero. I added the parts of each large score separately.
RIQITE carried digits before CMRSS ordered the sums. I timed one
combined test. I did not compute confidence limits.

In riposte I treated 25 units independently in each of 2,000 blocks
of 50. For rank $r$ within a block I used $2r - 51$ and $(2r - 51)^2$.
Both scores remain whole after centering. I optimized the C++ loop
for two columns. These times do not tell us how much we would save
with riposte's six default representations. Several use decimal values
that the prototype does not accept.

## Reusing the same sums

For 10,000 draws on the laptop, drawing and summing took 4.301 seconds
with matrices and 2.013 seconds directly in C++. After computing the
table once I timed each combination separately.

| riposte combination | Direct time through the p-value (seconds) | Time for combination alone (milliseconds) |
| --- | ---: | ---: |
| Quadratic | 2.102 | 0.36 |
| Cauchy | 2.105 | 3.42 |
| Hybrid | 2.107 | 5.33 |
| Maximum | 2.108 | 6.56 |
| Minimum p | 2.113 | 11.32 |

For every seed and draw count I reproduced the same sums in the same
order, final random number state and p-values with both calculations
on both machines. For example, with seed 901 and 10,000 draws I got
$p = 0.6434$ in CMRSS and $p = 0.7940$ for riposte's minimum-p test.

The [replication files](../dev/batch-benchmark/README.md) include
the full results. We used an internal function for this comparison.
As of fastRI 0.0.0.9005, callers can use
[`fastRI::sample_rank_sums()`](public-rank-sums.md).
Neither downstream package has changed.
