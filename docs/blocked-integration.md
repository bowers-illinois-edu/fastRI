# Where to use fastRI for blocked experiments

We completed the isolated CMRSS comparison. We can use fastRI
to draw assignments for binary treatments when we randomize independently
within blocks and give each subset of the fixed treated count equal
probability. Each package would keep its own statistics, ties and
p-value conventions. I would keep the current defaults so researchers
can reproduce published results from seeds.

## CMRSS

I would keep the CMRSS sampler as the default. In our mixed study the
median time for the polynomial test and all 64 limits on the laptop was
1.34 seconds with either sampler. The [results](cmrss-blocked.md) cover
both ways of combining polynomial scores and the combination across
blocks for Stephenson scores.

## RIQITE

I would propose batching for complete randomization first. In the local
RIQITE 1.0.2 checkout at `9fb3074`, `null_dist()` calls `assign_CRE()`
unless we supply assignments. With Wilcoxon scores it treats row 1 as
rank 1, row 2 as rank 2 and so on. Under complete randomization every
set of treated ranks of the right size is equally likely. With pairs,
which ranks belong to each pair matters.

I checked the sharp null of no effects with one independently and
uniformly chosen treated unit in each of the pairs (1, 2) and (3, 4).
In unit order the ranks are 1, 4, 3, 2. We treated units 2 and 4 for a
rank sum of 4 + 2 = 6. The four possible sums are 4, 3, 7, 6. The exact
upper tail is 2/4. Passing the same matrix in unit order to
`pval_quantile()` gave sums of 4, 5, 5, 6 under the null and a p-value
of 1/4.

From `~/repos/fastRI`, the following R code uses the local RIQITE functions.

```r
source("../RIQITE/R/whole_numbers.R")
source("../RIQITE/R/rank_sum_helpers.R")
source("../RIQITE/R/RI_Quantile_20220919.R")
Y <- c(1, 4, 3, 2)
Z <- c(0, 1, 0, 1)
A <- cbind(c(1, 0, 1, 0), c(1, 0, 0, 1),
           c(0, 1, 1, 0), c(0, 1, 0, 1))
drop(crossprod(A, rank(Y)))
drop(crossprod(A, 1:4))
mean(drop(crossprod(A, rank(Y))) >= sum(Z * rank(Y)))
pval_quantile(Z, Y, k = 4, c = 0, method.list = list(name = "Wilcoxon"),
              Z.perm = A)
```

Reordering the rows by outcome rank recovered 2/4 here. For quantile
hypotheses, adjusted ranks can change with the hypothesized effects.
This example does not establish a general blocked quantile procedure.
I would ask the maintainers which stratified method they intend to use
before proposing a change to that calculation.

## Other packages

- In RItools I would try fastRI in `simulate_T_under_null()` on the
  local development branch. I would retain the quadratic statistic,
  the observed assignment correction and the simulated values.
- In riposte I would replace only the random draws in
  `riposte_over_draws()` after coordinating the package rename.
  I would keep the observation first and share each draw across all
  representations. The separate Huber tie issue concerns scoring.
- For ri2 I would propose an optional function that returns batches
  for `conduct_ri()`. I would use fastRI only when the randomizr
  declaration specifies the same design. In the earlier blocked
  example at 10,000 draws, batching lowered median peak memory from
  360 to 237 MiB but increased median time from 3.155 to 3.274 seconds.
  Both versions used the same fastRI assignments.

Should we test the change to the blocked confidence limits proposed
in [the CMRSS results](cmrss-blocked.md)?
