# Repeating the exact p-value comparison

We ran these scripts on macOS (arm64) and Linux (Koelsch) on December
16, 2026 with R 4.6.2, fastRI 0.0.0.9006, coin 1.4-6 and libcoin 1.0-13.
The laptop used the checked installation with clang++ and -O2. On Koelsch
we installed fastRI in a separate library with PKG_CXXFLAGS=-O2.
We updated coin from 1.4-5 in Koelsch's mambaR461 environment.
The [source notes](../../docs/codeberg.md) identify the algorithms.

## Commands

With those versions of coin and libcoin installed, we can run from
the fastRI root with Python 3 on macOS or Linux. We build in a temporary
directory so R leaves the source checkout alone.

```sh
set -e
root="$PWD"
work=$(mktemp -d)
mkdir "$work/lib"
cd "$work"
R CMD build --no-build-vignettes "$root"
R CMD INSTALL --preclean --library="$work/lib" fastRI_*.tar.gz
cd "$root/dev/exact-coin"
R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}" python3 run.py "$work/repeat"
Rscript --vanilla summarize.R "$work/repeat"
```

For the archived runs we used the same checked source archive on both
machines. Its SHA-256 digest was
`bceb8c022ae8231ecc20c9580f10853da7fad7b8a41d33ba9a54836163267172`.
The CRAN coin archive had digest
`3873774a641ed07906ba51ea00c8aec8b7cb0abbadf19b9275a45c4a0a6ac10e`.

We reproduced [summary.csv](summary.csv) from the saved files in this directory.

```sh
Rscript --vanilla summarize.R laptop koelsch
```

## What we checked

We used all six assignments in a four-unit trial and all twelve in
a two-stratum trial with ties. We checked both tails for each observed
assignment. For the seven timed cases we used R's Wilcoxon,
hypergeometric and binomial probabilities or combined smaller
distributions in [test-agreement.R](test-agreement.R).
We checked a second coin method for the two pair designs.
That gives $2(6+12+7+2)=54$ comparisons. The columns in each
`agreement.log` give the case, tail, observed sum, reference probability,
fastRI probability and coin probability.

We required relative error at most $10^{-10}$ against the reference.
In the third rank case we treated rank 32 and ranks 34 through 64.
Only this assignment and treating ranks 33 through 64 qualify. The exact upper tail is
$2/\binom{64}{32}$. An absolute tolerance of $10^{-10}$ would accept zero.

## Time and memory

[worker.R](worker.R) starts from [prepared inputs](cases.R). We fit
`coin::independence_test()` with `exact("shift")` and extract the p-value.
For pairs we also fit `coin::symmetry_test(paired = TRUE)` after subtracting
one from each score. Treating one unit per pair reduces every sum by
80. The ties and both tail probabilities stay the same.

[run.py](run.py) sets common numerical libraries to one thread.
We choose a batch size per method from a pilot aiming at 0.08 CPU
seconds. We alternate the order over six batches or use all six
orders for three methods. In `times.csv` the elapsed and CPU seconds
cover a batch. We divide each by calls before taking medians.
We check every returned p-value outside the timed interval.

For `peak.csv` we start a fresh R process for each measurement,
then repeat in reverse method order. We use the operating system's
peak resident memory from `wait4` in bytes on macOS or KiB on Linux.
We convert to MiB. Each process loads both packages and prepares the
same data. The baseline skips the test. Each other process runs
one test. The `paired` rows refer to coin's symmetry test.

## Interpreting the comparisons

Koelsch had a load average near 40 on 40 logical processors. We compare
methods within each machine. We did not time the reuse of a fitted
distribution or the drawing of assignments.

On Koelsch, coin returned 1.0000000000000002 for the lower tail of
the rare rank case. We preserved the original [output](koelsch/agreement.log).
We compared the printed probabilities from both packages before
rounding them for the [results table](../../docs/exact-coin.md).

## Comparing the two ways of storing partial sums

We saved the original runs above separately from the results in
[arrays](arrays/summary.csv). On both machines we installed the same
source archive of fastRI 0.0.0.9006 for this second comparison.
Its SHA-256 digest was
`db5663d823afc79f5ae09d823ac9158bd4d7286edf487fe0ff7112f2828bb8cb`.

From this directory, after running `run.py` as above, we can compare
both storage methods in the same installation.

```sh
R_LIBS="$work/lib${R_LIBS:+:$R_LIBS}" Rscript --vanilla compare-storage.R "$work/repeat"
```

In [compare-storage.R](compare-storage.R) we verified that fastRI used
arrays at the default limit and the map when we set the limit to zero.
We alternated the order over six batches. For each timed call we
compared the p-value with the same independent reference as before.
We measured memory separately for the default and coin methods.
We ran the two timing comparisons separately, so the median for
the array can differ slightly between them.

We can reproduce the summary and compare the two storage methods
using the archived runs.

```sh
Rscript --vanilla summarize.R arrays/laptop arrays/koelsch
```

```r
for (machine in c("laptop", "koelsch")) {
  d <- read.csv(file.path("arrays", machine, "storage.csv"))
  print(machine)
  print(aggregate(cbind(elapsed_ms = 1000 * seconds / calls,
                        cpu_ms = 1000 * cpu / calls) ~ design + method + array_bytes,
                  d, median))
}
```
