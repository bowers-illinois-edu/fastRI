# Which assignments can we count together?

[Rosenbaum, Observational Studies, second edition](https://doi.org/10.1007/978-1-4757-3692-2),
Section 2.10, gives us a way to compare assignments.
[Mehta, Patel and Senchaudhuri (1992)](https://doi.org/10.1080/10618600.1992.10474574),
Section 3.1, give us a way to count assignments that yield the
same sum. We can use both ideas without storing a graph of every
assignment.

## What the lattice represents

Suppose we treat two of four units uniformly. Following Rosenbaum
(pp. 56--60), put the units in decreasing order of score. Number
their positions 4, 3, 2, 1. Give tied units distinct positions
but keep their actual scores equal. We can record an assignment
by the two positions we treated.

| Treated positions | Scores when the ordered scores are 3, 2, 2, 1 | Sum |
| --- | --- | ---: |
| 4, 3 | 3 + 2 | 5 |
| 4, 2 | 3 + 2 | 5 |
| 4, 1 | 3 + 1 | 4 |
| 3, 2 | 2 + 2 | 4 |
| 3, 1 | 2 + 1 | 3 |
| 2, 1 | 2 + 1 | 3 |

Moving either position higher without lowering the other cannot
decrease the sum. We cannot order (4, 1) and (3, 2) this way.
One has the highest and lowest scores. The other has the two
middle scores. Their sums happen to agree here. Giving the top
unit a score of 4 breaks that tie.

Taking the larger position in each coordinate gives (4, 2).
Taking the smaller gives (3, 1). We can do this for any two
assignments within each stratum. These operations give the lattice
that Rosenbaum attributes to Savage. This lattice orders assignments.
The statistic can take unevenly spaced values.

For the upper tail of a treated sum we can often classify many
assignments by checking only two. Given some treatment choices, finish each
stratum once with the highest eligible scores and once with the
lowest. If even the highest completion falls below the observed
statistic, discard all completions. If the lowest reaches it, count
them all. Otherwise split on another choice. We must split into
disjoint groups because two upward paths can reach the same assignment.

This works for a maximum of fixed sums if every sum increases or
stays constant in the same order. We can order each stratum
separately even when the treated fractions differ. It can fail for a squared
deviation. In the table the mean is 4. As the sum increases from
3 to 4 to 5, its squared deviation goes from 1 to 0 to 1.

## Computing only the upper tail

Add a pair with scores 1 and 0. Independently treat one member.
Suppose the observed total is 5. We now have $6\times2=12$
equally likely assignments. We can discard both ways to make 3
in the first stratum because even $3+1$ falls short.

| First sum | Ways to make it | Qualifying choices in the pair | Assignments reaching 5 |
| --- | ---: | ---: | ---: |
| 3 | 2 | 0 | 0 |
| 4 | 2 | 1 | 2 |
| 5 | 2 | 2 | 4 |

The upper tail is $(2+4)/12=1/2$. Four assignments tie 5.
Dividing by the eight assignments left after discarding those
starting at 3 would give $6/8$. We must retain the original
denominator when we drop sums.

Mehta and colleagues process one score category at a time.
For a group of $g$ units tied at one score, treating $j$ of them
represents $\binom gj$ choices under uniform randomization.
Under uniform randomization we add the numbers of ways to
reach each treated count and partial sum after each category. They work backward to find the maximum remaining
contribution. They use that maximum to discard partial sums
during the forward calculation (pp. 29--31). They also discard
impossible sums when combining strata (pp. 32--33).

For fastRI I would record how far each stratum's sum falls below
its maximum. Here the total maximum is $5+1=6$. To reach 5 we can
lose at most $6-5=1$. No later stratum can undo a loss. For
integer scores we need only keep losses 0 and 1 when combining
completed strata. Within an unfinished stratum we must also
account for the best possible completion. For lower tails we
can negate the scores.

## Drawing from the design

Suppose we still need to treat $r$ of $n$ remaining units.
The number of completions treating $j$ in the next group of
$g$ is $\binom gj\binom{n-g}{r-j}$. Dividing by $\binom nr$
gives the hypergeometric probability. To return actual labels
we also choose the $j$ units uniformly and recurse on the rest.
Each complete subset then has probability $1/\binom nr$.
For several sums we may omit identities only when all the units
in a group have identical vectors of scores.

This is also how we partition [numbered subsets](assignment-theory.md).
Our current code groups ten positions at a time. For sums we could
group identical scores instead. Suppose we start uniformly
on the six assignments in Rosenbaum's diagram (p. 56). We pick
one of the neighboring assignments uniformly. From (4, 3) we must go to (4, 2).
From (4, 1) or (3, 2) we have a half chance of going there.
After one step the probability of (4, 2) is
$1/6+1/12+1/12=1/3$, twice the required $1/6$.
I would retain independent subset draws.

## What this could give riposte

Suppose two of five units in a block have outcome 1. The other
three have outcome 0. Treat two units. There are three ways to
treat no ones, $2\times3=6$ ways to treat one and one way to
treat both. The exact upper tail at one treated success is
$(6+1)/(3+6+1)=0.7$.

For each fixed score that gives identical values to units with
the same outcome in this block, these three cases suffice.
If zeros score $a$ and ones score $b$, the three sums are
$2a$, $a+b$ and $2b$. Keep all score columns together and
weight the three rows by 3, 6 and 1. If two zeros have different
adjusted scores, grouping by outcome alone no longer works.

For a test that uses just one sum we can discard impossible
values early. For riposte's default minimum-p test we may need
the entire joint distribution to compute the component mid-p
values. A small joint table could still save work even when we
cannot discard a single row.

## Later methods to compare

The [OpenAlex citation index](https://openalex.org/works/W2059526500)
identified the first two papers and both R packages below.
The other methods solve related problems. I found no comparison
establishing a single fastest method across these designs.

- [Hirji and Vollset, Algorithm AS 293](https://academic.oup.com/jrsssc/article/43/3/541/6990255)
  cite the 1992 paper. They provide Fortran code for ordered tables
  with particular attention to equally spaced scores.
- [Senchaudhuri, Mehta and Patel (1995)](https://doi.org/10.1080/01621459.1995.10476558)
  used control variates when exact tests took too long.
  For fastRI we could compute an exact tail for simpler scores.
  On each draw we would subtract the simpler tail indicator from
  the desired indicator, then add the known probability to the
  average difference. With a fixed choice of simpler scores this
  estimates the desired tail without bias. It helps if the variance
  of the difference is smaller by enough to offset the extra computation.
  We still need a separate argument for test validity.
- [CATTexact](https://rdrr.io/cran/CATTexact/src/R/CATTexact.R)
  implements backward bounds for a one-sided trend test.
  [rema](https://cran.r-project.org/web/packages/rema/index.html)
  uses C++ for rare event meta-analysis with additional conditioning.
  Neither returns general treatment assignments.
- [SAS PROC NPAR1WAY](https://support.sas.com/documentation/cdl/en/statug/63962/HTML/default/statug_npar1way_a0000000203.htm)
  documents both counting and discarding whole groups of completions.
  [coin](https://cran.r-project.org/web/packages/coin/refman/coin.html)
  offers the shift algorithm for blocked positive integer scores.
  Its implementation of [van de Wiel's split-up algorithm](https://doi.org/10.1007/s180-001-8328-6)
  can handle noninteger scores without blocks.
- [Ekvall and colleagues](https://doi.org/10.1093/bioinformatics/btaa1007)
  parallelized Green's algorithm for integer scores on a GPU.
  They timed computation of a distribution. We need a separate
  comparison for generating assignments.

## Sensitivity analysis

Rosenbaum uses Holley's inequality to bound sign-score tests
(pp. 151--152). For arrangement-increasing statistics under his
hidden bias model, Proposition 19 (pp. 153--154) reduces the
search for upper and lower bounds to binary covariate vectors
ordered within each stratum. We still have to choose how many
ones to use in each stratum. We cannot assume the result for
an arbitrary statistic or use uniform counts under unequal odds.
