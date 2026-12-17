# Computing the covariance and quadratic statistic in C++

I recommend keeping both C++ changes in the prototype. For 5,000 units
and 10,000 draws with outcomes recorded to 15 significant digits, I
spent about half as long on the full test on both machines.

## Time for the full two-sided test

I measured seconds from the recorded outcomes to the combined p-value.
All versions used the same C++ sampler. In the first column of times
I used R for the covariance and for evaluating the quadratic statistic.
The other columns show which of those two calculations I moved to C++.
I used exact arithmetic throughout.

The table gives medians over three seeds for 5,000 units and 15
significant digits. I treated 25 units in each block
of 50. The seeds changed only the treatment assignments. I used one
set of 5,000 outcomes. For the smaller study I used the first 500.

| Machine | Draws | Both in R | Covariance in C++ | Evaluation in C++ | Both in C++ |
|---|---:|---:|---:|---:|---:|
| Laptop | 1,000 | 1.809 | 0.969 | 1.526 | 0.976 |
| Laptop | 10,000 | 4.795 | 3.895 | 3.162 | 2.427 |
| Koelsch | 1,000 | 3.770 | 2.428 | 3.544 | 2.139 |
| Koelsch | 10,000 | 8.495 | 7.104 | 5.831 | 4.443 |

At 1,000 draws on the laptop, using C++ for the covariance alone took
0.007 seconds less than using it for both. I would avoid choosing a
different version on that basis. At 10,000 draws the three laptop
times with both changes ranged from 2.43 to 2.61 seconds. With both
calculations in R they ranged from 4.65 to 6.54 seconds.

With outcomes recorded to two decimal places, I would still use
both changes. At 5,000 units and 10,000 draws the median fell from
2.34 to 1.60 seconds on the laptop and from 4.18 to 2.38 on Koelsch.

Across two machines, two study sizes, two recording precisions,
two draw counts and three seeds, I compared the versions
$2^4 \times 3 = 48$ times. I finished the full test sooner with
both C++ changes than with both calculations in R in all 48 cases.
I finished fastest with both C++ changes in 45 cases.

## Ties and p-values

I reproduced every signed sum, every exact quadratic value, all seven
component p-values and every combined p-value from the earlier
one-pass runs. The final random number states also matched. The
[replication files](../dev/riposte-sums/README.md#four-ways-to-compute-the-quadratic-statistic)
include all $4 \times 48 = 192$ runs.

I compared versions of the prototype using the same riposte draft
to compute the six scores. In a separate [Huber example](joint-riposte.md#when-changing-the-row-order-changes-a-tie),
changing the row order still changed the combined p-value from
0.44 to 0.40. We need to resolve that before integration.

## Peak memory

For the same 10,000 draws, median peak memory for the whole R process
rose from 300 to 367 MiB on the laptop. On Koelsch it fell from 231
to 198 MiB. The sampler processes 128 draws at a time. We still
convert all the sums to text together to pass them to C++. We also
hold the quadratic values in C++ while R copies them. These timings
do not tell us how much each copy contributes to peak memory.

We later [compared batch sizes on Koelsch](quadratic-batches.md)
using the same inputs. We have not measured the effect on the laptop.
