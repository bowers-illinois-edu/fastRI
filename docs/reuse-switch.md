# When did restoring the unit list save time?

I recommend trying reuse first for `sample_rank_sums()` with
few treated units. The timings for returning assignment matrices
were less consistent. I would test a rule on new stratum sizes
before changing the package.

## Counts supported on both machines

We compared the [private version of cpp_smaller](reuse-units.md)
with the public version. We ran 118 designs on the laptop and
Koelsch. In each design we fixed the number treated in one stratum.

I chose a practical requirement before timing. On each machine
reuse had to reduce the median time by at least 5% and take less
time for at least three of four paired seeds. We started with one
unit in the smaller group. We kept increasing the count until the
first tested count that missed either requirement.

We chose the range using 1,000 assignments. We checked it with
10,000 assignments and four new seeds. The table ends each range
at the last tested count before the first miss in either run.
A dash means we could not establish a range starting at one.

| Units | Rank test, treated count | Return labels, treated count | Return labels, control count |
|---:|---:|---:|---:|
| 57 | - | - | - |
| 100 | 1 | - | - |
| 820 | 8 | - | - |
| 2,049 | 41 | 10 | - |
| 10,000 | 200 | 100 | 10 |

For the rank test with fewer controls than treated units we
could not establish a range at any size. We tested selected
counts. At 10,000 units, for example, the tested treated counts
through 200 were 1, 2, 10, 50, 100 and 200. We next tested 500.
We cannot locate an exact change between 200 and 500.

For the rank test all 15 cases we chose at 1,000 draws qualified
again at 10,000. For labels 12 of 14 did. The two misses were one
control among 820 and 50 controls among 10,000. In the latter
design reuse reduced laptop time by 3% at 50 controls but by 5.3%
at 100. With 2,049 units, two and ten controls qualified in both
runs but one did not. We retained [all these reversals](../dev/reuse-switch/thresholds.csv).

## Why the arm matters

With 10 treated out of 10,000 we choose 10 units and add 10
scores. With 10 controls we also choose 10 units but add 9,990
scores. We [sum treated scores directly](assignment-theory.md)
to preserve ties. Reusing the list leaves that work unchanged.

Here are median milliseconds for the whole rank test with 10,000
assignments. We computed the ranks before timing.

| Treated out of 10,000 | Laptop current | Laptop reuse | Koelsch current | Koelsch reuse |
|---:|---:|---:|---:|---:|
| 10 | 8.98 | 3.04 | 32.29 | 11.65 |
| 200 | 56.27 | 53.35 | 192.39 | 181.03 |
| 500 | 138.32 | 138.47 | 450.29 | 451.20 |
| 9,990 | 81.85 | 78.37 | 427.70 | 409.94 |

For 200 treated we saved $(56.27-53.35)/56.27 = 5.2\%$ on the
laptop. We should expect some uncertainty near 5% with four
seeds. Koelsch had other jobs running.

## Reproducibility

For each method per machine we checked
$118(4)(1{,}000+10{,}000)=5{,}192{,}000$ treated sums against
replayed labels. The ordered replay checksums, ties, upper-tail
counts and final R random states agreed across builds and machines.
In eight records R printed a different last digit in the CSV.
We [verified the same values in memory](../dev/reuse-switch/README.md#verifying-decimal-output)
for every possible tail count.

We then [tested the 2% rule](reuse-validation.md) in new large
strata and in studies with several stratum sizes.
