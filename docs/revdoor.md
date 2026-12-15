# Exact rank-sum tests with revdoor

In fastRI 0.0.0.9003 we added `exact_rank_sums()` for complete
randomization. I used it to supply the null rank sums to RIQITE
and CMRSS. Both packages returned the same p-values they computed
with their own generators. Neither package has to depend on fastRI
to run its existing tests.

## Time through the p-value

I tested whether the largest individual effect was at most zero.
In RIQITE I used Stephenson scores with $s = 10$. In CMRSS I combined
those scores with Wilcoxon scores. I treated the highest even ranks
among distinct outcomes. I ran the complete calculations three times
per version in one R session on each machine after running both
versions on smaller designs.

The table gives median elapsed milliseconds through the p-value.
Each pair of times gives the package's usual calculation first and
the calculation using the installed fastRI function second.

| Machine | Package | 8 of 16 treated | 8 of 20 treated | 10 of 20 treated |
| --- | --- | ---: | ---: | ---: |
| Laptop | RIQITE | 14.5 -> 0.8 | 219.4 -> 9.1 | 249.7 -> 6.5 |
| Laptop | CMRSS | 25.7 -> 13.0 | 332.8 -> 189.1 | 477.1 -> 203.5 |
| Koelsch | RIQITE | 28.3 -> 1.8 | 330.7 -> 18.5 | 614.5 -> 11.9 |
| Koelsch | CMRSS | 55.3 -> 25.5 | 595.3 -> 290.4 | 893.0 -> 377.8 |

I measured [peak memory with the earlier Rcpp prototype](../dev/revdoor/README.md#memory-and-time-for-the-prototype).
I used a fresh R session for each p-value in those runs. We cannot
attribute differences between the two sets of timings to changes in
the C++ code because we also changed how we ran the tests.

On the laptop I also listed all binary vectors with the required number
treated. I reproduced the p-values for all three designs independently.
For example, with $Y = 1, \ldots, 20$ I treated ranks 6, 8, 10, 12,
14, 16, 18 and 20. I got 0.032794 for RIQITE and 0.104184 for CMRSS.
The two tests use different statistics.

## What we changed

Both packages ordinarily store the treated indices and a matrix of
treatment indicators. With revdoor we sum the scores once for the first
assignment. At each subsequent assignment we subtract the score of the
unit leaving treatment and add the score of the unit entering treatment.
We store the rank sums for each assignment. We never store the full
assignment matrix.

In CMRSS we keep the sums together because we need both p-values
for each assignment. CMRSS still sorts the sums and computes the null
distribution of the smaller p-value. I did not time those steps separately.

## Where I would use it

The function accepts whole-number scores under complete
randomization. In the [decimal example](../dev/revdoor/README.md#checking-the-generator-and-decimal-ties)
we got 3/70 instead of 4/70 after reversing the rows.
RIQITE stores a large whole number in several parts. The C++ function
updates the sum of each part separately. fastRI checks that the sums
stay within range. RIQITE carries digits after addition.

With 10 of 20 treated we visited all 184,756 assignments. With 15 of
30 we would still have to visit all 155,117,520. For studies where
we sample assignments I would keep independent draws. The first
10,000 assignments in a fixed order can give a
[distorted null distribution](permutations.md).

## Calling the function

```r
r <- 1:6
scores <- cbind(Wilcoxon = r, Stephenson = choose(r - 1, 2))
sums <- exact_rank_sums(scores, m = 2)
```

For this example we return 15 rows with two sums each. If the output
would exceed one million entries (8 MB of numbers), fastRI stops
before allocation. The caller can raise the limit explicitly.

For large scores RIQITE can supply one column per part of the score.
fastRI checks that we can add each column exactly. RIQITE must
carry the digits before comparing sums. We can use fastRI on its own.

The [credits](credits.md) identify the sources of the algorithms and
code. The [reproduction instructions](../dev/revdoor/README.md) show
how to use fastRI with local copies of the two packages.

In the [package tests](../tests/testthat/test-exact-rank-sums.R)
we treat ranks 1 and 6. The smaller p-value is 5/15. For all five
pairs containing rank 6 the Stephenson p-value is at most 5/15.
For ranks 4 and 5 the Wilcoxon p-value is 4/15, so we include that
sixth pair in the combined test. We get 6/15. The
[integration tests](../dev/revdoor/test-shared.R) use both local packages.
