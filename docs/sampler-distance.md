# Choosing among three assignment samplers above 2,048 units

I would test [a different way to choose one row](integer-draws.md)
before changing the cutoffs in fastRI. By accounting for how often
R draws again we picked the fastest method in 70 of 72 comparisons.
If we reduce those retries, we may change which method is fastest.

## What we measured

We [saved our predictions](../dev/storage-and-draws/distance/predictions.csv)
before timing either machine. We used the earlier times at 2,048
and 2,049 units. We assumed that apart from retries, time grew in
proportion to the number of units. For each task on each computer
we assumed the same time per retry across methods.
The [protocol](../dev/storage-and-draws/distance/protocol.md)
gives the calculation and the treated counts.

We used one stratum of 2,304, 3,072 or 3,840 units. At each size we
tried four treated fractions near 32% and 43%. We asked for labels,
one treated sum or three together. That gave us $3(4)(3)=36$
comparisons per machine. For each method we took the median time
over three seeds, each with 10,000 assignments.

## How often we picked the fastest method

We timed direct selection and two methods that initially mark
each unit with probability 3/8 or 1/2 before correcting the count.
For each choice below we divided its time by the fastest median.
The last column gives the largest such ratio across both computers.

| How we chose | Laptop | Koelsch | Largest ratio |
|---|---:|---:|---:|
| Predict times using retries | 34/36 | 36/36 | 168/143 = 1.175 |
| Reuse the earlier winner at 1,025 units | 23/36 | 20/36 | 255/163 = 1.564 |
| Use the 32% and 43% cutoffs | 21/36 | 27/36 | 252/191 = 1.319 |

We changed our choice from the earlier winner in 31 cases.
We saved time in 13 of 15 on the laptop and all 16 on Koelsch.
Our largest saving was on Koelsch with 990 treated out of 3,072
for three sums. Direct selection took 816 milliseconds.
With the 3/8 start we took 563, saving $816-563=253$ milliseconds.

We lost time twice on the laptop.

| Request | Treated | Prediction, ms | Earlier winner, ms |
|---|---:|---:|---:|
| Labels | 743 of 2,304 | 3/8 start, 162 | Direct, 147 |
| One sum | 1,691 of 3,840 | 1/2 start, 168 | 3/8 start, 143 |

We [checked the ordered results and final random states](../dev/storage-and-draws/distance/README.md)
across machines for all $36(3)(3)=324$ requests per machine.
We did not time whole tests or include the time spent learning
from earlier runs. Some measured differences were just one or
two milliseconds. We cannot infer a universal rule from these
[72 comparisons](../dev/storage-and-draws/distance/scores.csv).

Should we test the [15-bit conversion](integer-draws.md) next?
