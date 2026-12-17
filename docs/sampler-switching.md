# When should fastRI change how it draws an assignment?

I recommend keeping the measured 32% and 43% cutoffs in the
`cpp_rule` option. We can predict where each algorithm
uses the fewest calls to R's random integer generator without
seeing any outcomes. For large strata I get **30.54% and 42.81%**
if I count every call equally. I would use the measured times
to choose between methods close to those percentages.

## What changes at 40%?

Suppose we treat 4,000 of 10,000 units. We can select 4,000 units
one at a time. Or we can mark each unit independently with probability
3/8 or 1/2, then add or remove marks to reach 4,000. We propose units
uniformly with replacement. We switch a label only if that brings us
closer to 4,000. At 60% treated we can count controls instead.

The initial marks and the correction treat all units alike. Renaming
units leaves the probability of each final set unchanged. We can turn
any set of 4,000 units into any other by renaming units. So each set has
the same probability for either start.

Suppose we start with exactly 3,750 marks. We need 250 additions.
On the first try we can mark any of 6,250 units. We expect to make
$10000/6250$ proposals for that addition. After each addition we have one
fewer eligible unit. For the last addition we expect
$10000/6001$ proposals. Starting above 4,000, we can remove only marks.

For a stratum of $n>56$ units let $m$ be the required size of the
smaller group, with $1 \le m \le n/2$. Let $K$ be the number of
initial marks. For independent marks with probability $q$ we average
over $K \sim \mathrm{Binomial}(n,q)$. To move up from $j$ marks we
must have started at or below $j$. To move down from $j$ we must
have started at or above $j$. So the expected number of proposals is

$$
A_q(n,m)=
\sum_{j=0}^{m-1} \Pr(K\le j)\frac{n}{n-j}
+
\sum_{j=m+1}^{n} \Pr(K\ge j)\frac{n}{j}.
$$

For each group of up to 30 units we draw three random integers
for the 3/8 start or one for the 1/2 start. For 10,000 units we
need $\lceil 10000/30\rceil=334$ groups. At 40% the expected
totals are $3(334)+408=1410$ and $334+2231=2565$ after rounding.
Changing the outcomes cannot change these numbers.

```r
n <- 10000
m <- 4000
up <- 0:(m - 1)
down <- (m + 1):n
for (q in c(3/8, 1/2)) {
  additions <- sum(pbinom(up, n, q) * n / (n - up))
  removals <- sum(pbinom(down - 1, n, q, lower.tail = FALSE) * n / down)
  initial <- ceiling(n / 30) * if (q == 3/8) { 3 } else { 1 }
  print(c(start = q, calls = initial + additions + removals))
}
```

## Where the expected numbers of calls cross

As $n$ grows, suppose $m/n$ approaches a fixed fraction
$0<p\le 1/2$. We can replace $K$ by $\lfloor nq\rfloor$ when
computing the limit per unit. Each extra correction takes at most
$n/m$ proposals on average. The expected distance between these
two starting counts is at most $\sqrt{nq(1-q)}+1$ by the binomial
variance. After division by $n$ the difference in expected calls
per unit therefore tends to zero.

Starting above the target, we sum reciprocals from $m+1$ through
$\lfloor nq\rfloor$ after dividing by $n$. The limit is $\log(q/p)$.
Below the target we count unmarked units the same way to get
$\log((1-q)/(1-p))$. At $p=q$ the correction per unit tends to zero.

Direct selection takes $p$ calls per unit in the limit. Below 3/8,
the 1/2 start takes $\log(4/3)-2/30$ more calls per unit than 3/8.
We therefore compare direct selection with 3/8. Above 3/8, even
the largest value for 3/8, $3/30+\log(5/4)$, is less than 3/8.
We therefore compare the two marking methods. Each difference
changes sign once because one side increases while the other decreases.

| Methods | Equal calls per unit | Smaller group |
|---|---|---:|
| Direct and 3/8 | $p=3/30+\log((3/8)/p)$ | 30.54% |
| 3/8 and 1/2 | $3/30+\log((5/8)/(1-p))=1/30+\log((1/2)/p)$ | 42.81% |

```r
uniroot(function(p) { p - 3/30 - log((3/8)/p) }, c(.2, 3/8), tol = 1e-10)$root
(1/2) / (1/2 + (5/8) * exp(2/30))
```

## Why the fastest method can differ

I calculated the expected calls for every possible count in the
smaller group. We [timed the three fastRI methods separately](../dev/storage-and-draws/strata/summary.csv)
for 116 designs on two machines. We timed every count from 30%
through 45% at 60 units. For the other sizes we used one percentage
point steps. The last two columns show how often we selected the
fastest method by median time, including ties.

| Units | 3/8 needs fewest calls | Comparisons | By expected calls | By 32% and 43% |
|---:|---:|---:|---:|---:|
| 60 | 19--25 | 40 | 35 | 37 |
| 100 | 31--42 | 64 | 60 | 60 |
| 500 | 153--213 | 64 | 55 | 61 |
| 1,000 | 306--427 | 64 | 55 | 61 |
| Total | | 232 | 205 | 219 |

We first chose 32% and 43% for [10,000 units](sampler-range.md).
When we compared all 153 rules again on these [smaller strata](sampler-strata.md),
we chose the same cutoffs to minimize the largest slowdown.

At 31% of 10,000 units, [we timed the same test](../dev/storage-and-draws/range/summary.csv)
with 10,000 assignments. On the laptop direct selection took
0.713 seconds versus 0.782 for 3/8. On Koelsch 3/8 took 2.241
seconds versus 2.456 for direct selection.

Even on one machine, [R](https://github.com/wch/r-source/blob/trunk/src/main/RNG.c#L848-L872)
can do different amounts of work inside one call. With rejection
sampling, R draws 16 bits per attempt at these two sizes.
For 1,024 choices R keeps ten bits and accepts every draw.
For 1,025 it keeps eleven bits and retries whenever it gets one
of the $2048-1025=1023$ unusable values. When we correct marks we keep proposing from all units.
In direct selection we have only 1,024 choices left after the
first selection.

We [tested the prediction](sampler-hardware.md) at 1,023, 1,024 and
1,025 units on two machines. With 330 treated, increasing the size
from 1,024 to 1,025 changed which method ran fastest on both.
