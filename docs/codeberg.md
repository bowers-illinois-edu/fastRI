# Ideas from Torsten Hothorn's Codeberg repository

We inspected [the package sources at revision 26462eb](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg)
on December 16, 2026. We timed coin 1.4-6 from CRAN. The R files
and C implementations in `pkg/coin` matched that release even though
the authors had changed the version to 1.4-7. We did not time
`pkg/devel/coin`.

## Storing partial sums for exact tests

Torsten Hothorn, Henric Winell, Kurt Hornik, Mark van de Wiel and
Achim Zeileis wrote coin. In their [implementation of the shift
algorithm](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/coin/src/StreitbergRoehmel.c#L65-L97)
of Bernd Streitberg and Joachim Roehmel they store counts in an array with a row for each treated count and
a column for each sum. They update rows from high counts to low so
that they cannot count the same unit twice. Hothorn used the same
arrangement in [wilcox](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/wilcox/src/StreitbergRoehmel.c#L71-L119).
For blocked designs the coin authors [combine distributions across
blocks in R](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/coin/R/ExactDistributions.R#L31-L82).

In [our comparison](exact-coin.md) we held ranks and treatment counts
fixed while changing the observed sum. We then [timed both storage
methods](exact-arrays.md) in fastRI while keeping the same rules for
stopping early. With the array we store the probability of each
unresolved sum at a given treated count in its own cell.

For a different statistic, Hothorn computes the [Smirnov upper tail](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/smirnov/src/smirnov.c#L123-L158)
directly with one row of probabilities. He checks the threshold at
the ends of tied groups. The specific recursion depends on how the
two empirical distribution functions differ along the ordered sample.

## Sampling treated counts when scores repeat

We had [proposed grouping identical scores](assignment-lattice.md).
We now have a second implementation to compare against. In our
[earlier comparison](../dev/smaller-group/timing/worker.R) we passed
matrices to `libcoin::LinStatExpCov()`. When we also supply [both
indices `ix` and `iy`](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/libcoin/R/libcoin.R#L27-L54),
Hothorn and Winell [draw a table within each block](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/libcoin/src/libcoin.c#L7697-L7730)
using R's `S_rcont2`. They keep the row and column totals fixed.

For example, suppose three units score zero and two score one. We
treat two of the five. Of the ten possible assignments, we can treat
two zeros in three ways, one of each score in six ways or two ones in
one way. The upper tail at one is $(6+1)/10=0.7$. If we sampled
the three distinct sums uniformly we would instead get $2/3$.

For fastRI we could draw how many units we treat in each score group
within a stratum using the multivariate hypergeometric distribution.
We can share the counts across several sums only if units in each
group have identical values in every score column. We still need
individual labels when the researcher supplies a statistic that uses
them.

Hothorn's [inum](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/inum/R/inum.R#L13-L53) records combinations
and their frequencies. We would group only [equal stored values](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/inum/R/enum.R#L24-L38).
Hothorn and Kurt Hornik use [stratum-specific moments and draws](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/free1way/R/free1way.R#L1058-L1133)
in the free1way sources. Hothorn also uses [`r2dtable()` in lehmann](https://codeberg.org/thothorn/coin/src/commit/26462ebf616876caa178baf339ac921a1199edf9/pkg/lehmann/R/pq.R#L42-L51).
We can use these R implementations to check the joint moments
we need for the Strasser-Weber normal approximation.

The next decision about the exact calculation is in
[the timing comparison](exact-coin.md).
