# Complete randomization near equal group sizes

We used the [same benchmark](../fractions/README.md) as for 10%,
50% and 90% treated. We replaced the two outer allocations with
4,900 and 5,100 treated units. We kept the 10,000 scores, six seeds,
draw counts and order of methods unchanged. See the
[comparison](../../../docs/near-balance.md).

We used the fastRI 0.0.0.9005 source archive from the
[public sampler comparison](../public/README.md) on both machines.
We used R 4.6.2, libcoin 1.0-13 and one thread for numerical libraries.
The laptop used Apple clang 21. Koelsch used GCC 15.3. Both compiled
fastRI with `-O2`. Each run used a fresh R process. As before,
we timed libcoin's moment calculations and extraction of simulated
sums. We excluded R startup, package loading, score generation and
verification from elapsed time. We measured peak resident memory
over the whole process.

## Reproduction

We used these commands from the fastRI root in Bash or zsh with
Python 3 and the R build tools. We used the same setup script
on both machines. We ran the verification after timing. We set
the order of methods for 49% to the one we used for 10% and the
order for 51% to the one we used for 90%.

```sh
set -eu
work=$(mktemp -d)
shasum -a 256 -c dev/smaller-group/public/source.sha256
R CMD build .
cp fastRI_0.0.0.9005.tar.gz "$work/"
d=dev/smaller-group/fractions
cp "$d/setup.sh" dev/smaller-group/timing/run.py "$work/"
sed -e 's/^sampler <- if (npairs > 0).*/sampler <- method/' \
    -e 's/counts <- 9L \* n \/ 10L/counts <- as.integer(Sys.getenv("TREATED"))/' \
    dev/smaller-group/timing/worker.R > "$work/worker.R"
sed -e 's/(1000, 5000, 9000)/(4900, 5000, 5100)/' \
    -e 's/treated \/\/ 1000/{4900: 1, 5000: 5, 5100: 9}[treated]/' "$d/fractions.py" > "$work/fractions.py"
sed -e 's/first 1,000 selected/first 4,900 selected/' \
    -e 's/read_draws(1000,/read_draws(4900,/' -e 's/read_draws(9000,/read_draws(5100,/' "$d/verify.R" > "$work/verify.R"
cd "$work"
sh setup.sh > run.log 2>&1
Rscript --vanilla verify.R
echo "$work"
```

We saved each machine's `times.csv` here as [laptop.csv](laptop.csv)
or [koelsch.csv](koelsch.csv). In this directory
`Rscript --vanilla summarize.R` verifies agreement and writes
[summary.csv](summary.csv). The summary includes medians, the range
of elapsed seconds and the largest peak memory in MiB.

For each machine we checked $3 \times 3 \times 2 \times 6=108$ tests
across three allocations, three methods, two draw counts and six seeds.
We compared the ordered sums and final state of R's random number
generator across machines. At 50% we also compared all
$3 \times 2 \times 6=36$ runs with the previous study.

At 49% and 51%, `cpp_smaller` selects the same 4,900 units at
the same seed. At 49% those units receive treatment. At 51% they
receive control. We verified that the two simulated sums added
to the total score of 87 on every draw. The observed groups overlap
because we treated the first 4,900 or the first 5,100 units.
We would not expect the observed upper-tail p-values to sum to one.

## Expected work for the proposed change

In this directory, `Rscript --vanilla expected.R` calculates the
expected number of calls to `R_unif_index()` per assignment.
We first average over the initial number treated. As a check we
also weight the cost of each switch by the probability we need it.
We have no timings for this proposed change.

## Tests before implementation

We adapted [the equal-group checks](../../outcome-tests/test-fair-bits.R)
and [the example with large scores](../test-smaller-group.R).
From the fastRI root we ran the independent R calculations with

```sh
TESTTHAT_EDITION=3 Rscript --vanilla dev/smaller-group/near-balance/test-unequal.R --reference-only
```

All 50 expectations held in R. In the five-unit example we used
seed 829 to find a draw for every possible combination of starting
labels and ordered switches. To calculate exact probabilities we
weighted those draws by how many orders of first visits would
produce the same switches. We did not use their observed frequencies.

For a separate comparison we ran the complete randomization test
at 30 of 60 and 5,000 of 10,000 against fastRI 0.0.0.9005. We used
the library from the timings. We reproduced the labels, sums and
final random state in both examples. At five units the current
sampler draws a subset by number. As expected, when we ran the full
script against that build, we saw different labels and a different
random state in the first test. Both methods can be uniform while
giving different assignments at a given seed.

We then [tested and timed the private C++ sampler](prototype/README.md)
on the laptop and Koelsch. We used the same method at five and
10,000 units in the private build.
