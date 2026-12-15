# Sampling several treated sums with sample_rank_sums()

Starting in fastRI 0.0.0.9005, package authors can call
`fastRI::sample_rank_sums()` to sum scores as the C++ sampler draws
treatment. The caller chooses the scores, handles ties and computes
p-values. We have left CMRSS and RIQITE unchanged.

For example, in the [CMRSS comparison](combined-sums.md) we combined
four Stephenson scores on the same 10,000 draws. We treated 250 of
500 units. On Koelsch the combined test took 0.117 seconds when
we generated matrices of assignments and 0.099 seconds when we
summed scores as we drew treatment. Median peak memory fell from
263 to 253 MiB. Both versions used the same C++ sampler. We got the
same sums and p-values for each of three seeds.

I repeated the CMRSS calculation on Koelsch with fastRI 0.0.0.9005
using `fastRI::sample_rank_sums` in place of the internal call in
[`combined.R`](../dev/batch-benchmark/combined.R). At both 1,000 and
10,000 draws I reproduced the [saved results](../dev/batch-benchmark/combined-koelsch.csv)
for seeds 901, 902 and 903. I compared the ordered sums, final random
number state and combined p-value. I did not compute confidence limits.

## What the caller gets

~~~r
z <- c(0, 1, 1, 0, 0, 1)
block <- rep(c("a", "b"), 3)
r <- rep(1:3, each = 2)
scores <- cbind(rank = r, top = as.numeric(r == 3))
sums <- fastRI::sample_rank_sums(scores, z, nperm = 10000, strata = block)
~~~

We treat one unit in block a and two in block b. Each of the 10,000
rows gives the sum of the treated ranks and the number of treated
units with the highest rank in their block. A rank sum of seven
can occur with either one or two top ranks. We need both scores
from the same draw to distinguish those cases. The caller adds the
observed assignment if the test requires it.

## Limits

Callers supply whole numbers in an ordinary numeric vector or matrix.
For tied midranks they can supply twice the ranks. For larger scores
they can supply the digits in separate columns of a plain matrix
and carry the digits after summing, as in the CMRSS comparison.

If we treat $m$ units, the sum of the $m$ largest absolute scores
in each column must be below $2^{53}$. This check can reject a safe
blocked design because it ignores which units can be treated together.
For example, with one treated per pair and scores $(2^{52},2^{52})$
and $(0,0)$, every possible sum is $2^{52}$. The check uses both
large scores and rejects their sum of $2^{53}$.

The [public examples in the tests](../tests/testthat/test-public-rank-sums.R)
cover ties, unequal treatment fractions and carrying digits.
