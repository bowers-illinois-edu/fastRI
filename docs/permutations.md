# Which treatment assignments should fastRI generate?

For a randomized experiment with two arms, we need to know who
receives treatment. We can often save time by drawing the treated
subset directly. Whether we should visit every subset or sample
subsets depends on the design and the number of possible assignments.

## When we can visit every assignment

Suppose we treat two of four units. There are 24 ways to order the
four units. We can exchange the two treated units or the two controls
without changing the assignment. That leaves 24 / (2 x 2) = 6
distinct assignments. Under complete randomization each has
probability 1/6.

[Will Timpson](https://medium.com/@rwillt/two-very-different-algorithms-for-generating-permutations-412e8cc0039c)
describes how to visit each distinct arrangement in dictionary order.
Starting with the sorted treatment labels, we could use
[`std::next_permutation`](https://eel.is/c%2B%2Bdraft/alg.permutation.generators)
to visit these six assignments.

```text
0011   0101   0110   1001   1010   1100
```

Suppose we observed `1001` with outcomes (10, 0, 0, 0). The treated
sum was 10. The exact upper-tail p-value is 3/6. If we stop after
three assignments, we never treat unit 1. None of those sums reach 10.

```r
y <- c(10, 0, 0, 0)
Z <- combn(4, 2, function(controls) { as.integer(!(1:4 %in% controls)) })
scores <- drop(crossprod(y, Z))
scores                         # 0 0 0 10 10 10
mean(scores >= 10)             # 3/6
mean(scores[1:3] >= 10)        # 0/3
```

The [GeeksforGeeks overview](https://www.geeksforgeeks.org/dsa/different-ways-to-generate-permutations-of-an-array/)
describes algorithms that change an ordering by swapping elements.
For a binary treatment we can go further. The C++ library
[`revdoor`](https://github.com/dstein64/revdoor) identifies one unit
leaving the treated subset and one entering it at each step. We
subtract the departing unit's score and add the entering unit's
score. In [standalone revdoor tests](revdoor.md), every updated
whole-number sum matched a fresh calculation. With decimals,
reversing the rows changed one exact p-value from 4/70 to 3/70.
With 10 of 20 treated, the [full exact tests](revdoor.md) on the
laptop took 0.031 instead of 0.350 seconds for RIQITE and 0.187
instead of 0.495 seconds for CMRSS. Each package returned the same
p-value with either method. These timings refer to the prototype.
The installed function `exact_rank_sums()` uses the same generator.

## When we sample assignments

For independent draws with replacement, we keep repeated assignments.
Suppose we now form pairs (1, 2) and (3, 4). We toss a separate
fair coin in each pair to choose one member for treatment. Each of
`0101`, `0110`, `1001` and `1010` then has probability 1/4.

To see why the separate tosses matter, suppose the fourth outcome
is 1. Only the observed assignment `1001` gives a sum of 11, so
the exact upper-tail p-value is 1/4. If we used one coin toss to
choose the same position in both pairs, we could get only `1010`
or `0101`. Neither gives 11.

In the public R interface we draw a matrix with one column per
assignment. Other packages can use each column for every statistic
they want to combine. We can discard each batch after scoring it.
The caller decides how to include the observed assignment.

```r
library(fastRI)
set.seed(701)
z <- c(1, 0, 0, 1)
y <- c(10, 0, 0, 1)
draw <- blocked_randomization_batches(z, c(1, 1, 2, 2), nperm = 10000,
                                      batch_size = 1000)
observed <- drop(crossprod(y, z))
hits <- 0
repeat {
  Z <- draw()
  if (is.null(Z)) { break }
  hits <- hits + sum(crossprod(y, Z) >= observed)
}
(1 + hits) / 10001
```

Here we add the observed assignment once to the 10,000 random draws.
We need only the number of simulated sums at least as large as the
observed one. We still draw from the whole design. Sampling more
often in the tail would require accounting for the changed probabilities.

## What takes time

The [Code Review discussion](https://codereview.stackexchange.com/questions/256236/generating-permutations-fast)
shows why allocating a separate object for every permutation can
dominate a timing comparison. For 100,000 units and 10,000 draws,
one full double matrix would occupy 100,000 x 10,000 x 8 = 8 billion
bytes before overhead. By default fastRI returns ten columns at a
time in this design, or 8 million bytes per batch. For a treated
sum the C++ prototype can skip writing the matrix entirely.

For a difference in medians, we need the treatment labels. In the
[ri2 comparison](benchmark-machines.md), using integer assignments
from fastRI shortened the full test relative to randomizr on both
machines. In [RIQITE](riqite-laptop.md), most of the memory savings
came from batching even with RIQITE's own generator.

## What can change a p-value

Even when we add outcomes in the same row order for every assignment,
we can lose a tie. In the [eight-unit example](decimal-ties.md) we
observed 4 + 5 + 7 + 8 = 24 tenths. Treating units 3, 6, 7 and 8
also gives 3 + 6 + 7 + 8 = 24 tenths. With decimals the C++ prototype
returned 2.4000000000000004 for the observed sum and 2.3999999999999999
for the other. We got 3/70 = 0.0429 instead of the exact upper-tail
p-value of 4/70 = 0.0571. For measurements recorded in tenths we can
sum whole tenths. Rounding without knowing the recording precision
can erase a real difference.

## Which sampler was faster?

With 100,000 units and 10,000 draws, the [new C++ sampler](complete-sampler.md)
took 1.236 seconds for the full treated-sum test on the laptop
under complete randomization. Libcoin took 4.209 seconds. In blocks
of 50 the default C++ sampler took 1.674 seconds, the new one 4.117
and libcoin 5.585. We saw the same ordering on Koelsch.

Those prototypes compute the sums while drawing. In fastRI 0.0.0.9004
the [public functions](assignment-interface.md) return batches of
assignments for any statistic. They use R by default. We timed the
[C++ option](cpp-samplers.md) separately with scoring in R.
