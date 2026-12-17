# Choosing a sampler for 2,049 units

I would keep fastRI's existing samplers unchanged. Our prediction
[identified the fastest method](../dev/storage-and-draws/2048/scores.csv)
in all 24 comparisons at 2,049 units. We could also have picked
the same 24 methods by reusing the winners at 1,025 units for
half as many treated. I would test where these two approaches
disagree before we ask researchers to time anything.

## What we predicted before timing

On each computer we timed 10,000 assignments at 2,047 and 2,048
units with 640, 660, 820, 880 and 902 treated. At 2,049 units we
first timed only 820 treated. We then [saved our predictions](../dev/storage-and-draws/2048/predictions.csv)
for the other four counts. Both computers verified the same file
before either started timing those counts.

For each count we returned either the labels, one treated sum or
three treated sums. We took the median time over three seeds for
each method. Both machines reproduced the ordered results and
final random states in all $297+108=405$ requests per machine.

## Why one more unit changed the choice

With 660 treated on the laptop the 3/8 start was faster than
direct selection at 2,048 units. At 2,049 the 3/8 start took
$152/91=1.67$ times as long. We measured these times in
milliseconds for one treated sum per assignment.

| Units | Laptop direct | Laptop 3/8 | Koelsch direct | Koelsch 3/8 |
|---|---:|---:|---:|---:|
| 2,047 | 89 | 81 | 393 | 333 |
| 2,048 | 89 | 80 | 392 | 333 |
| 2,049 | 91 | 152 | 395 | 440 |

With 2,048 choices R accepts every attempt. With 2,049 R rejects
2,047 of 4,096 possible values. In direct selection we face 2,049
choices only once. When correcting initial marks we ask R to choose
from all 2,049 units every time.

We used the [same calculation as at 1,025 units](sampler-hardware.md).
On the laptop at 820 treated, moving from 2,048 to 2,049 units
increased the time for the 1/2 start from 112 to 207 milliseconds.
We expect 455.47 proposals per assignment for that start. At
660 treated the 3/8 start needs about 310.47 proposals. We scaled
the extra time by the ratio of proposals. For the 3/8 start we
predicted $80+(207-112)(310.47/455.47)=144.8$ milliseconds.
For direct selection we kept the 2,048 time of 89 milliseconds.
We chose direct selection.

## Where hardware may matter

With 902 treated the fixed cutoffs select the 1/2 start on both
machines. We predicted 3/8 on the laptop and 1/2 on Koelsch. For
one sum the laptop took 122 milliseconds with 3/8 and 128 with
1/2. The 3/8 start won on two of three seeds. Koelsch took 380
and 330 milliseconds respectively. The 1/2 start won on all three
seeds. We cannot separate processor differences from other
differences between the machines, including the load on Koelsch.

## How often we picked the fastest method

We made $4(3)(2)=24$ comparisons. For each machine and treated
count the same method won all three tasks. We tested only four
new allocations at one stratum size.

| How we chose | Laptop | Koelsch | Largest time relative to fastest |
|---|---:|---:|---:|
| Saved prediction | 12/12 | 12/12 | 1.00 |
| Fixed 32% and 43% cutoffs | 6/12 | 9/12 | 1.67 |
| Fastest at 2,048 units | 6/12 | 4/12 | 2.10 |

After saving our predictions we [compared them with the winners at
1,025 units](../dev/storage-and-draws/2048/README.md). They agreed
in every case. The table excludes time spent measuring the methods
at nearby sizes. For a single study those timings could take
longer than the test.

I would next vary the distance above 2,048 while keeping the
treatment fractions close to those in this study. As the number
of units approaches 4,096, R retries less often. Should we test
whether accounting for those retries improves on reusing the
winners at 1,025?
