# Repeating the complete randomization comparison

We used the same fastRI 0.0.0.9005 archive on both machines as in
[the public sampler comparison](../public/README.md). We used R 4.6.2,
libcoin 1.0-13 and one thread per numerical library. The laptop used
Apple clang 21. Koelsch used GCC 15.3 in the mambaR461 environment.
Both compiled the package with `-O2`. The [source hashes](../public/source.sha256)
identify the package code. The [report](../../../docs/complete-fractions.md)
gives the results.

We used the [existing timing function](../timing/run.py) for each
measurement. In the [R script](../timing/worker.R) we set the
treated count and sampler for each call. We kept the other timing
rules unchanged. Each R process loaded both packages before timing.
We used seed 63 to draw 10,000 integer scores from -2 to 2. We
treated the first 1,000, 5,000 or 9,000 units for the observed sum.

For each of six seeds we used two draw counts, three treatment
fractions and three methods. We ran $6 \times 2 \times 3 \times 3 = 108$
tests per machine. At each draw count we used all six orders of
the three fractions. For each fraction we also used all six orders
of the methods. The two orders were not balanced jointly. We ran
1,000 assignments before 10,000 for each seed. The first 1,000
draws recur in the longer run with the same method and seed.

## Commands

From the fastRI root we can check the sources with
`shasum -a 256 -c dev/smaller-group/public/source.sha256`.
We used the source tarball from the laptop package check.
We can rebuild it with `R CMD build .`. With the tarball in
the repository root we can repeat the runs on each machine.

```sh
set -eu
work=$(mktemp -d)
cp fastRI_0.0.0.9005.tar.gz "$work/"
cp dev/smaller-group/timing/run.py "$work/"
cp dev/smaller-group/fractions/{setup.sh,fractions.py,verify.R} "$work/"
sed -e 's/^sampler <- if (npairs > 0).*/sampler <- method/' \
    -e 's/counts <- 9L \* n \/ 10L/counts <- as.integer(Sys.getenv("TREATED"))/' \
    dev/smaller-group/timing/worker.R > "$work/worker.R"
cd "$work"
sh setup.sh > run.log 2>&1
Rscript --vanilla verify.R
echo "$work"
```

The commands use Bash or zsh, Python 3, the R build tools and
libcoin. We saved each machine's `times.csv` here as
[laptop.csv](laptop.csv) or [koelsch.csv](koelsch.csv).
From this directory, `Rscript --vanilla summarize.R` checks the
two files and writes [summary.csv](summary.csv).

## Verification

The worker counts ties in the upper tail. For $B$ assignments with
$h$ simulated sums at least as large as the observed sum, we checked
libcoin's own result (`native`) against $h/B$. We used
$(1+h)/(1+B)$ for all reported p-values. We recomputed the observed
sum, hits and ties from the scores and saved draws on each machine.
We compared the ordered sums and the final R random number state by
SHA-256 across machines. We also compared the 90% runs with previous
results for the same sampler, seed and draw count.

For each seed, `cpp_smaller` selects the same 1,000 units for
treatment at 10% and for control at 90%. At each draw the two
treated sums therefore add to the sum of all scores. We verified
that identity for $6(1000+10000)=66000$ draws on each machine.
The two observed treated groups overlap. We do not expect their
upper-tail p-values to add to one.
