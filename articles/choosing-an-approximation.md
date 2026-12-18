# Choosing an approximation for a permutation p-value

If the normal and saddlepoint p-values both come out near 0.03, would
you reject at 0.05? In the example with ten matched pairs we would
reject with either approximation. With the exact p-value of 0.0546875 we
would not reject.

We will first see where both methods work well. Then we will change the
observed assignment, the scores or the blocks to see why accuracy can
change.

We test the sharp null of no effect on any unit. We hold the scores
fixed. We also fix the number treated in each block. We give all
assignments with those counts equal probability. We ask how often the
sum of treated scores would be **at least as large as the observed
sum**.

For the normal approximation we use the exact mean and standard
deviation under that design. We start without a continuity correction.
For the saddlepoint approximation, fastRI also uses information about
the shape of the distribution beyond its mean and variance. We use
observations strictly between the smallest and largest possible sums
because fastRI computes one-sided probabilities exactly at those
extremes.

``` r

library(fastRI)

compare <- function(score, treated, block, exact) {
  fit <- fastperm_spa_linear(score, treated, block, alternative = "greater")
  normal <- pnorm(fit$statistic, fit$mean, fit$sd, lower.tail = FALSE)
  c(Exact = exact, Normal = normal, Saddlepoint = fit$p.value)
}
```

## How far into the tail are we?

We treat one person in each of 120 pairs. We rank the absolute
within-pair outcome differences from 1 to 120, with no ties or zeros. In
each pair we give the higher outcome its rank and the lower outcome
zero. The treated sum is the Wilcoxon signed-rank statistic.

We compare two possible observations in this experiment. First the
higher outcome belongs to the treated person in pair 5 and pairs 78
through 120, where we number pairs by rank. Then we consider pairs 46
through 120 instead. Only the treatment labels change.

In R, [`psignrank()`](https://rdrr.io/r/stats/SignRank.html) gives the
exact probability of a sum at or below a specified value. To get our
upper tail, we can exchange treated and control labels in every pair.
The two sums add up to `sum(ranks)`. Each assignment has the same
probability as its opposite. So the chance of reaching or exceeding
`observed` equals the chance of a sum at or below
`sum(ranks) - observed`. This calculation also avoids subtracting a
probability very close to one from one.

``` r

ranks <- 1:120
rank_test <- function(high) {
  score <- c(rep(0, 120), ranks)
  treated <- c(!high, high)
  pair <- rep(ranks, 2)
  observed <- sum(ranks[high])
  exact <- psignrank(sum(ranks) - observed, length(ranks))
  compare(score, treated, pair, exact)
}

near <- rank_test(ranks == 5 | ranks >= 78)
rare <- rank_test(ranks >= 46)
```

|                       |       Exact |      Normal | Saddlepoint |
|:----------------------|------------:|------------:|------------:|
| Near 0.05             |    0.049139 |   0.0489495 |   0.0490039 |
| Farther into the tail | 1.76008e-13 | 5.37948e-12 | 1.73765e-13 |

Near 0.05 both approximations differ from the exact p-value by less than
0.0002. We would reject at 0.05 with any of the three methods.

In the second row, even reporting zero would give a tiny absolute error.
We can see the discrepancy by dividing by the exact p-value.

``` r

rare[c("Normal", "Saddlepoint")] / rare[["Exact"]]
#>      Normal Saddlepoint 
#>  30.5639116   0.9872556
```

The normal p-value is about 30.6 times the exact p-value. The
saddlepoint p-value is about 1.3% too small. Here we can use the exact
signed-rank distribution at either threshold. For other scores we need
to check the approximation in the part of the distribution we plan to
use.

## What if many assignments tie at the observed sum?

Now we have ten pairs. Each pair has scores 0 and 1. We treat the person
scoring 1 in eight pairs. With two choices per pair we can list all
`2^10 = 1,024` assignments. They give just eleven possible sums. In
`choices` each row gives the ten treated scores for one assignment.

``` r

choices <- as.matrix(expand.grid(rep(list(0:1), 10)))
totals <- rowSums(choices)
high <- 1:10 <= 8
tied <- compare(rep(0:1, each = 10), c(!high, high), rep(1:10, 2),
                mean(totals >= 8))
```

|              |     Exact |    Normal | Saddlepoint |
|:-------------|----------:|----------:|------------:|
| Eight of ten | 0.0546875 | 0.0288898 |    0.028339 |

We get sums above 8 in 11 assignments. Another 45 give exactly 8.
Including those ties gives `(11 + 45) / 1024 = 0.0546875`. Both
continuous approximations put the p-value below 0.05. Neither assigns
any probability to 8 itself.

For sums spaced one unit apart, we can approximate the probability at 8
by the normal area between 7.5 and 8.5. This puts the lower edge of our
upper tail at 7.5. Each pair contributes mean 1/2 and variance 1/4, so
we can try this continuity correction directly.

``` r

corrected_tied <- pnorm(7.5, 10 / 2, sqrt(10 / 4), lower.tail = FALSE)
corrected_tied
#> [1] 0.05692315
```

With this correction we would reach the same decision as with the exact
test. What happens when hardly any assignments tie?

## Can one block change which sums we can reach?

We keep ten pairs but now give the higher outcome in each pair a
different score, from 1 to 10. We add a block of 16 people. One person
scores 100. The other 15 score zero. We treat just one person in this
block.

Suppose we treat the person scoring 100 and get a treated sum of 1 from
the pairs. To check the approximations at 101 we reuse `choices` as
indicators for treating the higher score in each pair. We combine each
pair total with each of the 16 possible choices in the larger block.
Keeping all 15 zeros gives each assignment its correct weight.

``` r

large <- c(100, rep(0, 15))
high <- 1:10 == 1
score <- c(rep(0, 10), 1:10, large)
treated <- c(!high, high, large == 100)
block <- c(rep(1:10, 2), rep(11, 16))

pair_totals <- drop(choices %*% (1:10))
mixed_totals <- outer(pair_totals, large, "+")
mixed <- compare(score, treated, block, mean(mixed_totals >= 101))
```

|                                |    Exact |     Normal | Saddlepoint |
|:-------------------------------|---------:|-----------:|------------:|
| Ten pairs and one larger block | 0.062439 | 0.00501517 |    0.046888 |

Only one of the `16 * 1024` assignments gives exactly 101. Yet both
approximations would still lead us to reject at 0.05. The exact test
would not.

The pairs contribute at most `sum(1:10) = 55`. Without the person
scoring 100 we cannot reach 101. With that person we reach 101 unless we
treat the lower score in every pair. The exact p-value is therefore
`(1 / 16) * (1023 / 1024)`.

![Possible sums run from 0 to 55 and from 100 to 155. The exact upper
tail at 101 includes all but one assignment in the second
group.](choosing-an-approximation_files/figure-html/gap-1.png)

The normal approximation puts probability in the gap between 55 and 100.
The dashed line marks 100.5, half a unit below the observed sum of 101.
Even with this correction the normal p-value stays below 0.01.

``` r

fit <- fastperm_linear_cgf(score, treated, block)
corrected_mixed <- pnorm(100.5, fit$mean, sqrt(fit$variance), lower.tail = FALSE)
corrected_mixed
#> [1] 0.005299661
```

## What to check in a new study

- When an exact distribution applies, as it does for the untied signed
  ranks here, we can use it directly. For small designs we can list
  assignments within each block and combine them as above.
- With many ties at the observed sum or a block that can move the sum
  across a large gap, I would check the p-value even if the two
  approximations agree. For integer scores,
  [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
  can draw assignments with the observed treated count in each block.
- Near a cutoff, compare the distance to the cutoff with the uncertainty
  from sampling. In the first example the exact p-value is only 0.000861
  below 0.05. With 10,000 independent draws the standard error of the
  fraction reaching the observed sum is
  `sqrt(0.049139 * (1 - 0.049139) / 10000)`, about 0.0022. We could
  easily get an estimate on either side of 0.05.
- For a very small p-value, we need enough draws to see the tail. With
  10,000 draws the expected number reaching the second signed-rank sum
  is only `10000 * 1.76e-13 = 1.76e-9`. I would use the exact
  calculation here. Agreement near 0.05 gives no assurance about
  accuracy that far into the tail.
