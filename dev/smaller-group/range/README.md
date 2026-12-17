# Treatment fractions and the public sampler

We used two comparisons to choose and then verify the rule for
[`cpp_auto`](../../../docs/auto-sampler.md). We kept the
[earlier software and timing rules](../near-balance/prototype/README.md).
Each measurement used a new R process with one thread for numerical
libraries. We used 10,000 units with scores in -2 through 2, drawn once
per process at seed 63. We used seeds 901 through 906 to draw treatment.
For each design, method and seed we requested 1,000 and 10,000 assignments.
The shorter sequence repeats the beginning of the longer one.

We timed the observed treated sum, draws, simulated sums and upper-tail
p-value. For libcoin this included computing the moments and extracting
the simulated sums. We included ties and added the observation once.
We excluded startup, package loading, constructing the scores and
post-run checks. We measured peak resident memory for the whole process.

## Choosing the cutoffs

We compared the private C++ method, `cpp_smaller` in fastRI 0.0.0.9005
and libcoin 1.0-13. We rotated the six treatment fractions so each
appeared in each position once. For each fraction and draw count we
used all six orders of the methods. We ran
$6 \times 3 \times 6 \times 2 = 216$ tests on each machine.

We reused the two installed libraries from the [private comparison](../near-balance/prototype/README.md).
From the fastRI root at 0.0.0.9006, these commands reconstruct
the earlier sources and build both libraries in temporary directories.
We checked the original R and C++ sources against their saved hashes.

```sh
set -eu
work=$(mktemp -d)
sh dev/smaller-group/range/previous.sh "$work"
cd "$work/experiment"
sh build.sh > build.log 2>&1
sh range.sh > range.log 2>&1
tail -6 range.log
echo "$work/experiment/range/times.csv"
```

We saved [laptop.csv](laptop.csv) and [koelsch.csv](koelsch.csv).
On each machine we checked every tail. For the private method we drew
the labels again in batches of 100. All
$6 \times 6 \times (1000 + 10000) = 396000$ sums and all
$6 \times 6 \times 2 = 72$ final random states matched.

## Checking the public option

With fastRI 0.0.0.9006 we compared `cpp_auto`, `cpp_smaller` and libcoin.
We added 50% treated and a design with mixed strata after the six
fractions. We ran $8 \times 3 \times 6 \times 2 = 288$ tests per machine.

For the mixed design we repeated seven strata twenty times.
The sizes were 2, 57, 61, 100, 80, 100 and 100. We treated
1, 26, 33, 45, 64, 55 and 40 units respectively. We treated the
first units within each stratum for the observed statistic.
In the CSV files we identify this design by `design = other`
and $20 \times 264 = 5280$ treated units.

We used these commands from the fastRI root on each machine.

```sh
set -eu
work=$(mktemp -d)
d=dev/smaller-group/range/public
shasum -a 256 -c "$d/source.sha256"
mkdir -p "$work/auto/src"
cp -R DESCRIPTION NAMESPACE LICENSE R man tests "$work/auto/"
cp src/*.cpp src/*.h "$work/auto/src/"
cp "$d"/public.py "$d"/public.sh "$d"/verify.R dev/smaller-group/timing/run.py "$work/"
cp dev/smaller-group/timing/worker.R "$work/base.R"
cd "$work"
sh public.sh > run.log 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R_LIBS="$work/current" Rscript --vanilla verify.R
echo "$work/times.csv"
```

We saved [public/laptop.csv](public/laptop.csv) and
[public/koelsch.csv](public/koelsch.csv). In `dev/smaller-group/range`,
`Rscript --vanilla summarize.R` checks both experiments. We compared
hashes of all ordered sums and final random states across machines.
For complete randomization we also compared the public results
with the earlier runs of the corresponding methods for each seed.
The script writes [the private comparison](summary.csv) and
[the public comparison](public/summary.csv). Each includes median,
minimum and maximum seconds plus median and maximum peak memory in MiB.
