# Full tests using the public C++ samplers

We compared upper-tail tests of the sum of the treated scores.
We reused [the designs and timing rules](../timing/README.md)
from the private comparison. The [report](../../../docs/public-sampler-timing.md)
gives the times and peak memory. The CSV files here give the individual runs.

## What we measured

For each test we started a fresh R process with fastRI and libcoin
loaded. We used one thread for the numerical libraries. We generated
the data before timing. We drew the scores uniformly from the integers
from -2 through 2 with seed 63.

We timed each test from the observed sum through the upper-tail
p-value, including random draws and the sums on those draws.
For fastRI we called `sample_rank_sums()` and compared the returned
sums with the observed sum in R. For libcoin we used
`LinStatExpCov()` and `doTest()`. For libcoin we included moment calculations
and extraction of the simulated sums for verification. We excluded
the checks themselves and file output from the timings.
We measured the peak resident memory of each process over its
entire lifetime, including validation, in MiB.

For $B$ draws we counted $h$ sums at least as large as the observed
sum. We used $(1+h)/(1+B)$ for all methods. We also checked that libcoin
returned $h/B$ in the column named `native`.
Every method preserved the treated counts within strata. The same
seed can give different assignments with different methods.

## Designs and order

- For complete randomization we treated 90% of 10,000 units.
- For strata without pairs (`other`) we repeated groups of 500 units.
  We treated 1 of 3, 2 of 3, 12 of 56, 19 of 57, 29 of 58, 10 of 100,
  90 of 100 and 87 of 123 in each group.
- For `mixed` we put half the units in pairs with one treated member.
  We used the preceding groups of 500 for the remaining units.
- For `pairs` we put all units in pairs with one treated member.

We ran all three stratified designs at 10,000 and 100,000 units.
We used seeds 901 through 903 at both 1,000 and 10,000 assignments.
At a given seed the first 1,000 draws recur in the longer run.
We ran `cpp`, `cpp_smaller` and libcoin for every design. We added
`cpp_pairs` where there were pairs because it reproduces `cpp`
without pairs. We rotated the first method across seeds. Three
seeds do not put every method first when we compare four methods.
At each draw count we compared three methods in three settings
without pairs and four methods in four settings with pairs.
We made $3 \times 3 + 4 \times 4 = 25$ measurements per seed.
Two draw counts and three seeds gave $25 \times 2 \times 3 = 150$
measurements per machine.

After seeing different rankings for complete randomization across
machines, we repeated that design separately. We compared the
public option, the private prototype (`smaller`) and libcoin using
seeds 901 through 906. At each draw count we ran each method first
twice. We repeated the draws for seeds 901 through 903 and added
three new seeds. This gave $3 \times 2 \times 6 = 36$ measurements per machine.
We kept those results separate from the first comparison.

## How to repeat the comparison

Both machines used R 4.6.2, fastRI 0.0.0.9005 and libcoin 1.0-13.
We used Apple clang 21 on the laptop and GCC 15.3 on Koelsch.
Both compiled fastRI with `-O2`. The two builds share a version
number. The public build includes `cpp_smaller`. The other comes
from commit `4575757` with [the prototype patch](../smaller.patch).

We used the same source archive on both machines. We obtained it
from `devtools::check()`. Its SHA-256 hash was
`e8a69885599b55cee354c98853d96a0746c701b702e442f602a7caf905968e8c`.
The [source hashes](source.sha256) identify the code separately
because rebuilding a tarball can change its hash.

From the fastRI root, with the public source tarball in that
directory, we can run the following on each machine. A fresh
tarball can be built with `R CMD build .`. We used a Unix shell,
Git, patch, Python 3, the R build tools, libcoin and testthat.
We ran one method at a time on each machine.

```sh
set -eu
work=$(mktemp -d)
src=dev/smaller-group
mkdir -p "$work/complete/dev/smaller-group"
git archive 4575757 R man DESCRIPTION NAMESPACE LICENSE src | tar -xf - -C "$work/complete"
cp "$src"/build.sh "$src"/smaller.patch "$src"/test-smaller-group.R "$work/complete/dev/smaller-group/"
cp "$src"/public/repeat.sh "$work/"
cp "$src"/public/confirm.sh "$work/complete/"
cp "$src"/timing/run.py "$src"/timing/confirm.py "$work/"
sed 's/^sampler <- if (npairs > 0).*/sampler <- method/' "$src"/timing/worker.R > "$work/worker.R"
cp fastRI_0.0.0.9005.tar.gz "$work/"
cd "$work"
sh repeat.sh > run.log 2>&1
(cd complete && sh confirm.sh > follow.log 2>&1)
awk 'FNR>1 || NR==1' 1*.csv > main.csv
echo "$work"
```

We saved `main.csv` and `complete/repeat.csv` here as
`main-laptop.csv`, `repeat-laptop.csv`, `main-koelsch.csv`
and `repeat-koelsch.csv`. From this directory
`Rscript --vanilla summarize.R` checks both machines against
each other and compares the public option with the earlier
prototype results where available. The SHA-256 columns cover
the ordered sums with the final R random number state (`sha256`)
and that state alone (`rng`).

The [main summary](main-summary.csv) and [complete randomization
repeat](repeat-summary.csv) give the median, minimum and maximum
elapsed seconds plus the median and maximum process peaks.
