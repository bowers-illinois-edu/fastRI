# Choosing one row with equal probability

We [tested a private C++ conversion](integer-timing.md) from R's
random integers to row numbers. We kept R's random number generator
and left the public samplers unchanged.

## Why R draws again

We need one row out of five. R first produces random bits.
Each bit is a 0 or a 1. With three bits we have $2^3=8$
equally likely patterns. We can read them as integers from 0
through 7. R uses 0 through 4 to choose rows 1 through 5.
If R gets 5, 6 or 7, it draws three fresh bits.

Why leave any numbers unused? Suppose we use four bits instead.
Now we have $2^4=16$ possible integers. Here is one way to assign
them to rows.

| Integer | What we do |
|---|---|
| 0, 1, 2 | Choose row 1 |
| 3, 4, 5 | Choose row 2 |
| 6, 7, 8 | Choose row 3 |
| 9, 10, 11 | Choose row 4 |
| 12, 13, 14 | Choose row 5 |
| 15 | Draw four fresh bits |

If we gave 15 to row 1, it would have four chances in 16.
Each other row would have three. Instead, if we draw 15 we
have yet to choose a row. If the next draw is 7 we choose row 3.
We keep every previous treatment decision.

```r
# Each entry counts the inputs for one row in the table.
rows <- c(rep(1:5, each = 3), NA_integer_)
tabulate(rows, nbins = 5)  # 3 3 3 3 3
rows[16] <- 1L             # Give input 15 to row 1.
tabulate(rows, nbins = 5)  # 4 3 3 3 3
```

R retries a single integer before fastRI has selected a row.
Separately, when we need to add a treated unit, fastRI might
select a row already marked for treatment. We then need another
row. Changing how we generate integers only addresses the first
problem.

## Why we might save time at 2,049 units

In [R's default method](https://github.com/wch/r-source/blob/trunk/src/main/RNG.c#L848-L872)
R generates 16 random bits per attempt here. R keeps 12 of them
because $2^{11}=2,048$ is one short. With $2^{12}=4,096$ possible
values, R rejects $2,047/4,096=49.98\%$ of attempts.

We could ask R for 15 bits with `R_unif_index(32768)`. R would
still call `unif_rand()` once per attempt. We chose 15 because
in R 4.6.2 a request for 16 bits takes two calls. Since
$32,768=15(2,049)+2,033$, we can give each row 15 values and
reject $2,033/32,768=6.20\%$ of attempts. At 2,048 rows both
methods accept every value. There the extra arithmetic could
slow us down.

[Daniel Lemire's Algorithm 5](https://arxiv.org/pdf/1805.10941#page=6)
uses multiplication to perform this conversion. He discards the
same number of values as in the example but chooses different ones.
[Nevin Brackett-Rozinsky and Daniel Lemire](https://arxiv.org/abs/2408.06213)
also show how to get several independent choices from one random
integer. For the first two direct selections from 2,049 rows we
would need more than 15 bits because there are
$2,049(2,048)=4,196,352$ possible ordered pairs. We could try
that separately using the 30-bit integers we already use for marks.

## When would we reject fewer draws?

For any number of rows up to 32,768 we can never increase the
probability of rejection this way. At 2,049 rows, for example,
we can divide the 32,768 inputs into eight groups of 4,096.
In each group we can give each row one input, just as R does.
We can then pool the leftovers to give each row seven more.

The same argument works because every smaller power of two
divides 32,768. We only gain when we have enough leftovers to
give every row at least one more input. We can check all sizes
using the rejection probabilities.

```r
s <- 1:32768
old <- 1 - s / 2^ceiling(log2(s))
proposed <- (32768 %% s) / 32768
stopifnot(all(proposed <= old))
sum(proposed < old)  # 8656 sizes
```

## What we can borrow from RfastOfficial

[Rfast2's Sample.int](https://github.com/RfastOfficial/Rfast2/blob/68c1ec5c743bbdebb9d5530d233facf81a189e62/src/Random.cpp#L18-L38)
replaces a selected row with the last available row.
We [already do this](../src/assignment_batch.cpp#L88-L107).
In [Rfast2's integer sampler](https://github.com/RfastOfficial/Rfast2/blob/68c1ec5c743bbdebb9d5530d233facf81a189e62/src/Random.h#L24-L89)
the authors use the remainder after division by the number of
remaining rows. Even with uniform 32-bit inputs, for five rows
$2^{32}=5(858,993,459)+1$. The first row gets one extra input.
The difference is tiny. We can avoid it, as
[M. E. O'Neill explains for PCG](https://www.pcg-random.org/using-pcg-c-basic.html).

For a matrix, [Rfast's colShuffle](https://github.com/RfastOfficial/Rfast/blob/eaa0a9826b072799d63d46f13c8da4fa64ddbc64/inst/include/Rfast/matrix.hpp#L1569-L1583)
seeds each column separately using the [system clock](https://github.com/RfastOfficial/Rfast/blob/eaa0a9826b072799d63d46f13c8da4fa64ddbc64/inst/include/Rfast/helpers.hpp#L331-L334).
Rfast2 also seeds its integer sampler from the clock.
We want researchers to reproduce the assignments with `set.seed()`.
Changing how we use R's integers can change the assignments and
the next draw for an existing seed. That is why I would test a
separate sampler.

## Results

We [tested the conversion](../dev/storage-and-draws/integers/README.md)
on both machines. We still need to decide when to use it. Should
we [test a rule based on rejection probabilities](integer-timing.md)?
