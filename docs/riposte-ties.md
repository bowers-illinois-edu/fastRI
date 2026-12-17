# Direct sums for riposte's six representations

With the same exact scores, I reproduced the ties and p-values from
riposte's December 14 draft for all six representations. I recommend
that riposte specify the recorded outcomes and supply the scores to
fastRI. For now I would keep the prototype in `dev/riposte-sums/`.
For 100,000 units in 2,000 blocks I estimated 1.68 GiB for one
matrix of Huber scores alone.

## When a change of units changes the p-value

I chose a divisor of $2^{30}$ because R can store each of these
rescaled outcomes exactly. We treat one unit in the first block
and two in the second.

- Block A, units 1 through 4, has outcomes 3, 4, 5, 40.
- Block B, units 5 through 10, has outcomes 3, 7, 18, 9, 12, 22.

I used each of the $4 \times {6 \choose 2} = 60$ assignments once
as the observed assignment. For each I took the smallest two-sided
mid-p among the six scores. I included ties in full when comparing
that minimum with the minima under all 60 assignments. I omitted
the quadratic statistic.

With exact fractions I got the same 60 combined p-values before
and after rescaling. When I read each rescaled outcome at 15
significant digits, I got different combined p-values for 16 of
the 60 possible observed assignments.

For example, suppose we treated units 1, 8 and 9. The smallest
mid-p came from the distance to the farthest outcome in the same
block. We center those distances within each block before summing.
Under either reading, five assignments gave larger absolute sums.
With exact rescaling, four assignments tied, including the observed
one. At 15 significant digits, only two tied.

| Reading | Mid-p for maximum distance | Combined p-value |
|---|---:|---:|
| Exact | (5 + 4/2)/60 = 7/60 | 23/60 = 0.3833 |
| 15 significant digits | (5 + 2/2)/60 = 6/60 | 19/60 = 0.3167 |

With exact rescaling, 23 minima were at or below 7/60. After
rounding, 19 were at or below 6/60. I saved the [combined p-values
for all 60 assignments](../dev/riposte-sums/enumeration.csv).
I would keep outcomes in their recorded units. Exact summation
cannot recover ties we lose when reading the outcomes.

The older riposte 0.0.0.9017 could also add ties. In one block with
outcomes 0, 0.01, 0.02 and one billion, we treated the two highest.
Only one of six pairs reached that raw sum. Near the centered sum
of 500 million, riposte treated differences up to about 7.45 as
ties. For the upper tail I got 3/6 with that rule and 1/6 with
exact comparisons.

## Time and memory

I put the scores for each representation over one common denominator.
I split the numerators into integers small enough to sum exactly.
I used the same C++ sampler for both methods. I either multiplied
batches of assignments by those integers or summed them as I drew
the assignments. All paired runs gave identical sums and p-values.

I treated 25 of 50 units in each of ten blocks. These are median
seconds over three runs of 10,000 draws, from the six supplied
score vectors through the combined p-value. I excluded score
construction and the quadratic statistic.

| Machine | Recorded outcomes | Matrix | Direct |
|---|---|---:|---:|
| Laptop | 2 decimal places | 0.258 | 0.216 |
| Laptop | 15 significant digits | 0.558 | 0.460 |
| Koelsch | 2 decimal places | 0.342 | 0.317 |
| Koelsch | 15 significant digits | 0.681 | 0.666 |

On the laptop at 15 significant digits I spent 0.025 seconds
drawing and summing directly. I spent 0.399 seconds reconstructing
the totals, ordering them and computing p-values.

For Huber scores we divide by a different scale in each block.
With 2,000 blocks of 50 and outcomes at 15 significant digits,
I would need 2,251 columns to store the numerators over one
denominator. I estimate $100000 \times 2251 \times 8 / 2^{30} =
1.68$ GiB for that matrix alone. I did not measure peak memory.
I would next test how much memory we save by summing within blocks
before combining the exact totals.

The [replication files](../dev/riposte-sums/README.md) include
the 1,000-draw runs and scripts for both comparisons.
