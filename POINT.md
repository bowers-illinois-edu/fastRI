# The point of fastRI

fastRI is an R package for researchers who test the sharp null hypothesis
that treatment changed no one's outcome. They compare a test statistic with
its distribution over re-randomizations of treatment. They do this in
randomized experiments, and in observational studies in which, after matching
or stratifying, they treat assignment as random within the matched sets or
strata. The package is also for the authors of other packages that need such
p-values quickly: riposte calls these saddlepoint functions under the
original package name, fastperm.

A researcher should be able to choose the test statistic and the design for
scientific reasons, not because some software happens to cover them. The
statistic can be any function of the data, including statistics that are not
a sum of one score per matched set or stratum, such as a variance or a
quadratic form. The design can be matched, stratified, or cluster-randomized.

fastRI computes a p-value from a saddlepoint approximation to the
distribution of the statistic over re-randomizations, rather than by drawing
re-randomizations. When the statistic takes many distinct values, the
saddlepoint's error stays small as a fraction of the p-value even when the
p-value is very small. Speed is not the aim in itself, but it matters in
practice: riposte's combined test, computed from 1,000 brute-force
re-randomizations, takes about 75 seconds per p-value at a million units.

As of November 2026, the package returns saddlepoint p-values for linear and
quadratic statistics when treatment is permuted within strata. The
importance-sampling and Monte Carlo methods for other statistics, and
`perm_test()`, the one function that would choose among these methods for the
user, are planned and not built.

The package has two purposes, and Jake decided on 2026-12-06 to keep both
in one package for now. The first is fast permutation tests that other
packages can call, as riposte does. The second is to be the software for
the companion paper in `~/repos/fastperm-paper`. That paper is about
sensitivity analysis for hidden bias in observational studies: for a
p-value at or above the researcher's threshold as much as for one below it,
and for any test statistic in matched, stratified, and cluster-randomized
designs. A reader of the paper should be able to apply its methods to their
own data. The paper has no title yet, and Jake will choose its venue after
a first draft exists.

Rosenbaum's packages for matched designs (sensitivitymv, senstrat, and
others) compute most of their p-values from a normal approximation. fastRI does not
replace them where that approximation is accurate, such as for M-statistics
in large matched-pair samples. His packages are also faster there. fastRI
does not claim the saddlepoint is accurate when the statistic takes few
distinct values, as with small strata or heavily tied outcomes. There the
approximation can understate the exact p-value. No exact p-value can fall
below the smallest one the permutation distribution attains, yet the
saddlepoint can report values below it. fastRI tests hypotheses. It does
not estimate the size of effects.

## Future work

Sensitivity analysis is the subject of the companion paper, and the package
has no code for it yet. In an observational study the researcher would also
choose Gamma: an unmeasured covariate could make one unit's odds of
treatment as much as Gamma times another's within the same matched set.
When the p-value is below the researcher's threshold, fastRI would report
the largest p-value that hidden bias of that size could produce. When the
p-value is at or above the threshold, it would report the smallest. It
would do both for any statistic the researcher writes, by enumerating or
sampling assignments, by a saddlepoint approximation, or by a normal
approximation. Most existing functions compute the largest p-value from a
normal approximation, and only for statistics that are a sum of one score
per matched set or stratum. Whether the paper proves that one saddlepoint
formula gives the largest p-value at every Gamma is an open question in the
paper's outline.

The sensitivity code will sit in its own files and call only the functions
that fastRI exports, so that it can move to a separate package later. We
would split the package if the sensitivity code needs a dependency that the
fast functions do not need, if its functions keep changing after other
packages depend on the fast ones, or when the paper nears submission and we
want its software under a name a reader would search for.

Factorial, stepped-wedge, and regression-discontinuity designs are also
future work.
