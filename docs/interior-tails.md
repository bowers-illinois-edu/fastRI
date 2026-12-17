# Exact one-sided p-values for interior sums

The private C++ function
computes either inclusive tail for one fixed whole-number score per
unit. We kept the public saddlepoint functions unchanged.

## A decision at 0.05

In ten independent pairs scored 0 and 1, we treat one member of
each pair with equal probability. Suppose we treat eight units
with score 1. Of $2^{10}=1024$ assignments, ten give a sum of 9
and one gives 10. Another $10 \times 9 / 2 = 45$ tie at 8.
Omitting ties would give $11/1024 \approx 0.0107$. Including
them gives $56/1024 = 0.0546875$. At 0.05 we would reject only
if we omitted the ties.

```r
devtools::load_all()
score <- rep(1:0, 10)
treatment <- c(rep(1:0, 8), rep(0:1, 2))
pairs <- rep(1:10, each = 2)
.exact_linear_tail(score, treatment, pairs)  # 0.0546875
.exact_linear_tail(1:4, c(1, 0, 0, 1))     # 4/6
```

The second call treats two of four units under complete
randomization. Both 1 + 4 and 2 + 3 give 5. Four of the six sums
reach 5. The saddlepoint approximation gives 0.5.

## How we compute one tail

Following [Mehta, Patel and Senchaudhuri](assignment-lattice.md),
we process one group of equal scores at a time. For an upper
tail we start with the largest scores in each stratum. We discard
choices when no completion reaches the threshold. When every
completion reaches it, we add their total probability. We use
the original treated count in each stratum throughout.

For the remaining choices we need the sum so far and the number
treated in the current stratum. Suppose we treat three of six
units scored 3, 2, 1, 0, -2, -4. We want a sum of at least 1.
After considering 3, 2 and 1, we can have a sum of 3 in two ways.

| Already treated | Still needed | Qualifying choices from 0, -2, -4 |
| --- | --- | --- |
| 3 | Two units | 0 together with -2 |
| 2 and 1 | One unit | 0 or -2 |

Nine of 20 assignments reach 1. At most three combinations of
sum and treated count remain undecided at any step. We alternate
between two tables. With `max_states = 3` entries per table,
fastRI returns 9/20. With room for two, it stops with an error.

## What we verified

On December 16 we ran `devtools::check()` with R 4.6.2 on the
laptop. R reported zero errors, warnings or notes for fastRI
0.0.0.9006. All 1,261 expectations succeeded without skips.
These include the 229 [new expectations](../tests/testthat/test-exact-linear-tail.R).
We repeated the comparison using the built package. We
[enumerated](../dev/verify-exact-linear-tail.R) all $2^9=512$
treatment vectors under each of three layouts of the nine units.
For each observed vector we compared only assignments with the
same treated counts. Across $512 \times 3 \times 2=3072$ one-sided
p-values, the largest absolute difference was below $5 \times 10^{-16}$.

R rounds very small probabilities to zero. For example, treating
every higher score in 1,100 independent binary pairs gives an
upper tail of $2^{-1100}$. At that extreme the existing
`saddlepoint_tail()` with `log.p = TRUE` returns the log
probability, about -762.46. The private function returns only
ordinary probabilities.

We [compared exact p-values, time and peak memory](exact-coin.md)
with coin on both machines. With ranks 1 through 64 and 32 treated,
coin was faster near 0.05. fastRI was faster when just two assignments
reached the observed sum or higher.
