# Row order and the Huber score in riposte 0.0.0.9018

I recommend checking both middle positions with exact comparisons
in `riposte_exact_median()`. I reproduced the [earlier row-order
example](joint-riposte.md) in riposte commit c6199d6. A change in
row order changed the combined p-value from 0.44 to 0.40.
I tested a correction in a local R environment on both machines.

## The same 25 assignments

In each of two blocks we recorded outcomes 1, 2, M, M and 3M
with M equal to $10^{18}$. We treated the person with outcome 1 in
the first block and the person with outcome 2 in the second.
We used all $5 \times 5 = 25$ assignments. When we reordered the rows
we kept each person's treatment and outcome together.

| Row order | Current p-value | With the check |
|---|---:|---:|
| Original | 11/25 | 11/25 |
| Swap the first two people in block one | 10/25 | 11/25 |
| Swap the first two people in both blocks | 11/25 | 11/25 |
| Reverse all rows | 11/25 | 11/25 |
| Interleave the blocks | 11/25 | 11/25 |

In increasing order the absolute deviations from the median are
0, 0, $M-2$, $M-1$ and 2M. The middle value is $M-2$.
When riposte converts the deviations to ordinary R numbers for
sorting, R stores $M-2$ and $M-1$ as the same number. Which one we
put first can change the scale in Huber's score.

## The correction

For a proposed value at position j in increasing order, fewer
than j values must be smaller. At least j must be less than or
equal to it. We can check both conditions on the fractions that
riposte already stores. In even blocks we need to check both
middle positions before averaging. If either check fails, we can
use the same ordering of whole numbers that riposte uses for
exact p-values after putting the fractions over one denominator.

I checked the ten centered Huber scores against the values computed
from $M-2$. All six component p-values and the quadratic p-value
agreed across the five row orders after the change. The
[example and correction](../dev/riposte-fixed/README.md) run
without modifying riposte.

Should we propose this change to the riposte maintainers?
